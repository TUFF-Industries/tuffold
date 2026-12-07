; Inno Setup 6 installer script for Tuffold (Windows x86_64).
; Invoked by tools/package/windows.ps1 with /DMyAppVersion, /DStageDir,
; /DIconFile, and /DLicensePath.

#ifndef MyAppVersion
  #error "MyAppVersion must be defined"
#endif
#ifndef StageDir
  #error "StageDir must be defined"
#endif
#ifndef IconFile
  #error "IconFile must be defined"
#endif
#ifndef LicensePath
  #error "LicensePath must be defined"
#endif

[Setup]
AppId={{8F6E6E2A-4D2B-4E9C-A7E1-5B9D3A1C7E40}
AppName=Tuffold
AppVersion={#MyAppVersion}
AppPublisher=TUFF Industries
AppPublisherURL=https://github.com/TUFF-Industries/tuffold
DefaultDirName={autopf}\Tuffold
DefaultGroupName=Tuffold
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
LicenseFile={#LicensePath}
SetupIconFile={#IconFile}
UninstallDisplayIcon={app}\tuffold-app.exe
OutputBaseFilename=Tuffold-{#MyAppVersion}-windows-x86_64-setup
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
ChangesEnvironment=yes

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked
Name: "addtopath"; Description: "Add tuffold and tuffold-mcp to PATH"; GroupDescription: "Command-line tools:"

[Files]
Source: "{#StageDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{autoprograms}\Tuffold"; Filename: "{app}\tuffold-app.exe"
Name: "{autodesktop}\Tuffold"; Filename: "{app}\tuffold-app.exe"; Tasks: desktopicon

[Code]
procedure EnvRoots(var RootKey: Integer; var SubKey: String);
begin
  if IsAdminInstallMode then begin
    RootKey := HKEY_LOCAL_MACHINE;
    SubKey := 'SYSTEM\CurrentControlSet\Control\Session Manager\Environment';
  end else begin
    RootKey := HKEY_CURRENT_USER;
    SubKey := 'Environment';
  end;
end;

procedure AddToPath(const Dir: String);
var
  RootKey: Integer;
  SubKey, PathVal, Updated: String;
begin
  EnvRoots(RootKey, SubKey);
  if not RegQueryStringValue(RootKey, SubKey, 'Path', PathVal) then
    PathVal := '';
  if Pos(';' + Uppercase(Dir) + ';', ';' + Uppercase(PathVal) + ';') <> 0 then
    Exit;
  if PathVal = '' then
    Updated := Dir
  else if PathVal[Length(PathVal)] = ';' then
    Updated := PathVal + Dir
  else
    Updated := PathVal + ';' + Dir;
  RegWriteExpandStringValue(RootKey, SubKey, 'Path', Updated);
end;

procedure RemoveFromPath(const Dir: String);
var
  RootKey: Integer;
  SubKey, PathVal, Padded: String;
begin
  EnvRoots(RootKey, SubKey);
  if not RegQueryStringValue(RootKey, SubKey, 'Path', PathVal) then
    Exit;
  Padded := ';' + PathVal + ';';
  if StringChangeEx(Padded, ';' + Dir + ';', ';', True) = 0 then
    Exit;
  while (Length(Padded) > 0) and (Padded[1] = ';') do
    Delete(Padded, 1, 1);
  while (Length(Padded) > 0) and (Padded[Length(Padded)] = ';') do
    Delete(Padded, Length(Padded), 1);
  RegWriteExpandStringValue(RootKey, SubKey, 'Path', Padded);
end;

procedure CurStepChanged(CurStep: TSetupStep);
begin
  if (CurStep = ssPostInstall) and WizardIsTaskSelected('addtopath') then
    AddToPath(ExpandConstant('{app}'));
end;

procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
begin
  if CurUninstallStep = usPostUninstall then
    RemoveFromPath(ExpandConstant('{app}'));
end;
