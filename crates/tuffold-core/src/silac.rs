//! SILAC: stable isotope labelling by amino acids in cell culture.
//!
//! Each sample grows on lysine and arginine of its own isotopic composition,
//! so a peptide shows up once per sample in the same MS1 scans, its copies
//! apart by their labels' mass, and eluting together (¹³C and ¹⁵N don't
//! shift retention). The channels are light (no label), medium (Lys4: ²H₄,
//! Arg6: ¹³C₆) and heavy (Lys8: ¹³C₆ ¹⁵N₂, Arg10: ¹³C₆ ¹⁵N₄), the usual
//! triple-SILAC set. Their shifts are computed from those compositions; they
//! match Unimod's Label:2H(4) 4.025107, Label:13C(6) 6.020129,
//! Label:13C(6)15N(2) 8.014199 and Label:13C(6)15N(4) 10.008269.
//!
//! A peptide's channels can be told apart only when it holds a K or an R (a
//! protein's C-terminal peptide may have neither), and only when every K and
//! every R carries the same channel's label: a peptide with a heavy K and an
//! unlabelled R is a misidentification or incomplete labelling, and isn't
//! used.

use crate::reporter::{C13_SHIFT, N15_SHIFT};

/// ²H less ¹H.
const H2_SHIFT: f64 = 2.014_101_777_8 - 1.007_825_032_07;

/// How close (Da) a modification's mass must be to a label's to count as it.
const LABEL_TOLERANCE: f64 = 0.005;

/// One SILAC channel.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum SilacChannel {
    Light,
    Medium,
    Heavy,
}

impl SilacChannel {
    pub const ALL: [SilacChannel; 3] = [Self::Light, Self::Medium, Self::Heavy];

    pub fn name(self) -> &'static str {
        match self {
            Self::Light => "light",
            Self::Medium => "medium",
            Self::Heavy => "heavy",
        }
    }

    pub fn parse(text: &str) -> Option<Self> {
        Self::ALL
            .into_iter()
            .find(|c| c.name().eq_ignore_ascii_case(text.trim()))
    }

    /// The mass this channel adds to each lysine.
    pub fn lysine(self) -> f64 {
        match self {
            Self::Light => 0.0,
            Self::Medium => 4.0 * H2_SHIFT,
            Self::Heavy => 6.0 * C13_SHIFT + 2.0 * N15_SHIFT,
        }
    }

    /// The mass this channel adds to each arginine.
    pub fn arginine(self) -> f64 {
        match self {
            Self::Light => 0.0,
            Self::Medium => 6.0 * C13_SHIFT,
            Self::Heavy => 6.0 * C13_SHIFT + 4.0 * N15_SHIFT,
        }
    }

    /// The labelled channel whose label on `residue` weighs `delta`, if any.
    pub fn of_label(residue: char, delta: f64) -> Option<Self> {
        [Self::Medium, Self::Heavy].into_iter().find(|channel| {
            let label = match residue {
                'K' => channel.lysine(),
                'R' => channel.arginine(),
                _ => return false,
            };
            (delta - label).abs() <= LABEL_TOLERANCE
        })
    }
}

/// A peptide as SILAC sees it: its unlabelled form, its K and R count, and
/// the channel it was identified in.
#[derive(Debug, Clone, PartialEq)]
pub struct SilacPeptide {
    /// The sequence and its modifications other than the labels: the same
    /// for a peptide's copies in every channel.
    pub base: String,
    pub lysines: u32,
    pub arginines: u32,
    pub channel: SilacChannel,
}

impl SilacPeptide {
    /// Read a peptide's SILAC form from its sequence and its modifications
    /// as (position, mass delta): residues 1-based, the N-terminus 0 and the
    /// C-terminus the sequence length + 1 (terminal modifications are never
    /// labels, but they are part of `base`). `None` when it has no K or R,
    /// or its K and R don't all carry one channel's labels.
    pub fn from_peptide(sequence: &str, modifications: &[(usize, f64)]) -> Option<Self> {
        let residues: Vec<char> = sequence.chars().collect();
        let mut channel = None;
        let mut others: Vec<(usize, f64)> = Vec::new();
        let mut labelled = vec![false; residues.len()];
        for &(position, delta) in modifications {
            let residue = position
                .checked_sub(1)
                .and_then(|i| residues.get(i).copied());
            match residue.and_then(|r| SilacChannel::of_label(r, delta)) {
                Some(found) => {
                    if channel.is_some_and(|c| c != found) || labelled[position - 1] {
                        return None;
                    }
                    channel = Some(found);
                    labelled[position - 1] = true;
                }
                None => others.push((position, delta)),
            }
        }
        let sites: Vec<usize> = (0..residues.len())
            .filter(|&i| matches!(residues[i], 'K' | 'R'))
            .collect();
        if sites.is_empty() {
            return None;
        }
        let channel = channel.unwrap_or(SilacChannel::Light);
        // Light: no K or R labelled. Medium or heavy: every one of them.
        if sites
            .iter()
            .any(|&i| labelled[i] != (channel != SilacChannel::Light))
        {
            return None;
        }
        others.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let mut base = sequence.to_string();
        for (position, delta) in others {
            base.push_str(&format!(" {position}:{delta:+.4}"));
        }
        Some(Self {
            base,
            lysines: sites.iter().filter(|&&i| residues[i] == 'K').count() as u32,
            arginines: sites.iter().filter(|&&i| residues[i] == 'R').count() as u32,
            channel,
        })
    }

    /// The mass `channel`'s labels add to this peptide.
    pub fn shift(&self, channel: SilacChannel) -> f64 {
        f64::from(self.lysines) * channel.lysine() + f64::from(self.arginines) * channel.arginine()
    }

    /// Where this peptide's copy in `channel` sits, given its own m/z at
    /// `charge` (its copies differ only by the labels).
    pub fn mz_in(&self, channel: SilacChannel, mz: f64, charge: u8) -> f64 {
        mz + (self.shift(channel) - self.shift(self.channel)) / f64::from(charge)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn label_masses_match_unimod() {
        // Unimod monoisotopic deltas: Label:2H(4) 4.025107, Label:13C(6)
        // 6.020129, Label:13C(6)15N(2) 8.014199, Label:13C(6)15N(4) 10.008269.
        let close = |a: f64, b: f64| (a - b).abs() < 1e-6;
        assert!(close(SilacChannel::Medium.lysine(), 4.025107));
        assert!(close(SilacChannel::Medium.arginine(), 6.020129));
        assert!(close(SilacChannel::Heavy.lysine(), 8.014199));
        assert!(close(SilacChannel::Heavy.arginine(), 10.008269));
        assert_eq!(SilacChannel::Light.lysine(), 0.0);
    }

    #[test]
    fn labels_are_recognised_by_residue_and_mass() {
        assert_eq!(
            SilacChannel::of_label('K', 8.0142),
            Some(SilacChannel::Heavy)
        );
        assert_eq!(
            SilacChannel::of_label('R', 6.0201),
            Some(SilacChannel::Medium)
        );
        // 13C6 on a lysine (Lys6) isn't in the triple-SILAC set.
        assert_eq!(SilacChannel::of_label('K', 6.020129), None);
        assert_eq!(SilacChannel::of_label('S', 8.014199), None);
    }

    #[test]
    fn a_heavy_peptide_knows_its_light_partner() {
        // ELVISK with K8 at position 6, charge 2: the light copy sits
        // 8.014199 / 2 = 4.0070995 lower, the medium one (Lys4)
        // (8.014199 - 4.025107) / 2 = 1.994546 lower.
        let peptide = SilacPeptide::from_peptide("ELVISK", &[(6, 8.014199)]).unwrap();
        assert_eq!(peptide.channel, SilacChannel::Heavy);
        assert_eq!((peptide.lysines, peptide.arginines), (1, 0));
        assert_eq!(peptide.base, "ELVISK");
        let light = peptide.mz_in(SilacChannel::Light, 500.0, 2);
        assert!((light - (500.0 - 4.007_099_5)).abs() < 1e-6);
        let medium = peptide.mz_in(SilacChannel::Medium, 500.0, 2);
        assert!((medium - (500.0 - 1.994_546)).abs() < 1e-6);
    }

    #[test]
    fn copies_in_every_channel_share_one_base() {
        let light = SilacPeptide::from_peptide("MAKER", &[(1, 15.9949)]).unwrap();
        let heavy =
            SilacPeptide::from_peptide("MAKER", &[(1, 15.9949), (3, 8.014199), (5, 10.008269)])
                .unwrap();
        assert_eq!(light.channel, SilacChannel::Light);
        assert_eq!(heavy.channel, SilacChannel::Heavy);
        assert_eq!(light.base, heavy.base);
        assert_eq!(light.base, "MAKER 1:+15.9949");
        // One K and one R: 8.014199 + 10.008269.
        assert!((heavy.shift(SilacChannel::Heavy) - 18.022468).abs() < 1e-6);
    }

    #[test]
    fn terminal_modifications_keep_forms_apart() {
        // An N-terminally acetylated PEPTIDEK (position 0) and a C-terminal
        // amidation (position 9) are other peptides than PEPTIDEK: their
        // copies sit elsewhere and must not share its trace.
        let plain = SilacPeptide::from_peptide("PEPTIDEK", &[(8, 8.014199)]).unwrap();
        let acetyl =
            SilacPeptide::from_peptide("PEPTIDEK", &[(0, 42.010565), (8, 8.014199)]).unwrap();
        let amide = SilacPeptide::from_peptide("PEPTIDEK", &[(9, -0.984016)]).unwrap();
        assert_eq!(plain.base, "PEPTIDEK");
        assert_eq!(acetyl.base, "PEPTIDEK 0:+42.0106");
        assert_eq!(amide.base, "PEPTIDEK 9:-0.9840");
        assert_eq!(acetyl.channel, SilacChannel::Heavy);
        assert_eq!(amide.channel, SilacChannel::Light);
    }

    #[test]
    fn unlabellable_and_mixed_peptides_are_refused() {
        // No K or R.
        assert_eq!(SilacPeptide::from_peptide("PEPTIDE", &[]), None);
        // Heavy K with a light R.
        assert_eq!(SilacPeptide::from_peptide("AKR", &[(2, 8.014199)]), None);
        // Heavy K with a medium R.
        assert_eq!(
            SilacPeptide::from_peptide("AKR", &[(2, 8.014199), (3, 6.020129)]),
            None
        );
        // Two labels on one residue.
        assert_eq!(
            SilacPeptide::from_peptide("AK", &[(2, 8.014199), (2, 8.014199)]),
            None
        );
    }
}
