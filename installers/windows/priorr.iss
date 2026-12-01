; Installer of PriorR for Windows (Inno Setup 6: https://jrsoftware.org/isinfo.php).
; Built by .github/workflows/installers.yml:  iscc installers\windows\priorr.iss
; Installs for the current user (no administrator needed). It carries R (installed silently in
; PriorR\R, used only by PriorR) and the R packages of PriorR (library\), both prepared by the
; workflow: nothing else to install and no internet needed the first time. Asks for the shared
; folder of the lab and writes priorr.cfg.

#define AppVersion "4.2.2"
#define Root "..\.."

[Setup]
AppId={{6F2C1E5A-4B7D-4F1E-9C3A-8E2D5B7A1C40}
AppName=PriorR
AppVersion={#AppVersion}
AppVerName=PriorR v{#AppVersion}
AppPublisher=Bioinformatics Unit - Genetics and Genomics Department, IIS-Fundación Jiménez Díaz
AppPublisherURL=https://github.com/TBLabFJD/PriorR
DefaultDirName={localappdata}\Programs\PriorR
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
OutputDir=Output
OutputBaseFilename=PriorR-{#AppVersion}-setup
SetupIconFile=priorr.ico
UninstallDisplayIcon={app}\priorr.ico
LicenseFile=..\LICENSE.txt
WizardStyle=modern
Compression=lzma2
SolidCompression=yes

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"
Name: "spanish"; MessagesFile: "compiler:Languages\Spanish.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[Files]
Source: "{#Root}\launch.R"; DestDir: "{app}"; Flags: ignoreversion
Source: "{#Root}\PriorR.bat"; DestDir: "{app}"; Flags: ignoreversion
Source: "{#Root}\priorr.cfg.example"; DestDir: "{app}"; Flags: ignoreversion
Source: "{#Root}\README.md"; DestDir: "{app}"; Flags: ignoreversion
Source: "priorr.ico"; DestDir: "{app}"; Flags: ignoreversion
Source: "R-win.exe"; DestDir: "{tmp}"; Flags: deleteafterinstall
Source: "library\*"; DestDir: "{app}\library"; Flags: ignoreversion recursesubdirs createallsubdirs
Source: "{#Root}\app\*"; DestDir: "{app}\app"; Flags: ignoreversion recursesubdirs createallsubdirs; Excludes: "cache\*,shiny_bookmarks\*"

[Icons]
Name: "{userprograms}\PriorR"; Filename: "{app}\PriorR.bat"; WorkingDir: "{app}"; IconFilename: "{app}\priorr.ico"
Name: "{userdesktop}\PriorR"; Filename: "{app}\PriorR.bat"; WorkingDir: "{app}"; IconFilename: "{app}\priorr.ico"; Tasks: desktopicon

[Run]
; R for PriorR, without icons, file associations or registry entries (it doesn't change another R of the computer)
Filename: "{tmp}\R-win.exe"; Parameters: "/VERYSILENT /SUPPRESSMSGBOXES /NORESTART /SP- /CURRENTUSER /NOICONS /DIR=""{app}\R"" /MERGETASKS=""!desktopicon,!recordversion,!associate"""; StatusMsg: "Installing R for PriorR (a few minutes)..."; Flags: waituntilterminated
Filename: "{app}\PriorR.bat"; Description: "Start PriorR now"; Flags: postinstall nowait skipifsilent shellexec

[UninstallDelete]
Type: filesandordirs; Name: "{app}\R"
Type: filesandordirs; Name: "{app}\library"

[Code]
var
  SharedPage: TInputOptionWizardPage;
  FolderPage: TInputDirWizardPage;

procedure InitializeWizard();
begin
  SharedPage := CreateInputOptionPage(wpSelectDir, 'Data of the lab',
    'Where does PriorR keep the users, comments, classifications and profiles?',
    'Every computer of the lab must use the same shared folder to see the same users and comments.',
    True, False);
  SharedPage.Add('Only this computer (a folder "shared" inside PriorR)');
  SharedPage.Add('A shared folder of the lab (network folder)');
  SharedPage.SelectedValueIndex := 0;

  FolderPage := CreateInputDirPage(SharedPage.ID, 'Shared folder of the lab',
    'Choose the shared folder of the lab', 'For example \\server\genetics\priorr_data or Z:\priorr_data.',
    False, '');
  FolderPage.Add('');
end;

function ShouldSkipPage(PageID: Integer): Boolean;
begin
  Result := (PageID = FolderPage.ID) and (SharedPage.SelectedValueIndex = 0);
end;

procedure CurStepChanged(CurStep: TSetupStep);
var
  Cfg, Folder: String;
begin
  if CurStep = ssPostInstall then
  begin
    Cfg := ExpandConstant('{app}\priorr.cfg');
    // an update keeps the configuration of the lab
    if not FileExists(Cfg) then
    begin
      if SharedPage.SelectedValueIndex = 0 then
        Folder := 'shared'
      else
        Folder := FolderPage.Values[0];
      SaveStringToFile(Cfg, '# PriorR configuration of the lab (see priorr.cfg.example)' + #13#10 +
                            'shared_folder: ' + Folder + #13#10, False);
    end;
  end;
end;
