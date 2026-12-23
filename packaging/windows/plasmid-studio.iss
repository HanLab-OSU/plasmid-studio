; Windows installer for Plasmid Studio, built with Inno Setup 6
; (https://jrsoftware.org/isinfo.php).  packaging/make-windows.ps1 calls this
; with the version number, so keep the @...@ markers as they are.

[Setup]
AppId={{7C4B9F0D-3B6E-4C2A-9E1F-5A0D2B7C8E31}
AppName=Plasmid Studio
AppVersion=@VERSION@
AppVerName=Plasmid Studio @VERSION@
DefaultDirName={autopf}\Plasmid Studio
DefaultGroupName=Plasmid Studio
UninstallDisplayIcon={app}\plasmid_studio.exe
ArchitecturesInstallIn64BitMode=x64
OutputDir=..\..\dist
OutputBaseFilename=plasmid-studio-@VERSION@-windows-setup
Compression=lzma2
SolidCompression=yes
AlwaysRestart=no

[Files]
Source: "..\..\target\release\plasmid_studio.exe"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\icons\plasmid-studio.ico"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\..\BUILD.md"; DestDir: "{app}"; DestName: "BUILD.txt"; Flags: ignoreversion isreadme

[Icons]
Name: "{group}\Plasmid Studio"; Filename: "{app}\plasmid_studio.exe"; IconFilename: "{app}\plasmid-studio.ico"
Name: "{autodesktop}\Plasmid Studio"; Filename: "{app}\plasmid_studio.exe"; IconFilename: "{app}\plasmid-studio.ico"; Tasks: desktopicon

[Tasks]
Name: "desktopicon"; Description: "Add a shortcut to the desktop"

[Registry]
; double-clicking a sequence file opens it here
Root: HKA; Subkey: "Software\Classes\plasmidstudio.sequence\shell\open\command"; \
  ValueType: string; ValueName: ""; ValueData: """{app}\plasmid_studio.exe"" ""%1"""; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\plasmidstudio.sequence"; ValueType: string; \
  ValueName: ""; ValueData: "DNA sequence file"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\Applications\plasmid_studio.exe\shell\open\command"; \
  ValueType: string; ValueName: ""; ValueData: """{app}\plasmid_studio.exe"" ""%1"""
Root: HKA; Subkey: "Software\Classes\.dna\OpenWithProgids"; ValueType: string; \
  ValueName: "plasmidstudio.sequence"; ValueData: ""; Flags: uninsdeletevalue
Root: HKA; Subkey: "Software\Classes\.gb\OpenWithProgids"; ValueType: string; \
  ValueName: "plasmidstudio.sequence"; ValueData: ""; Flags: uninsdeletevalue
Root: HKA; Subkey: "Software\Classes\.fasta\OpenWithProgids"; ValueType: string; \
  ValueName: "plasmidstudio.sequence"; ValueData: ""; Flags: uninsdeletevalue

[Run]
Filename: "{app}\plasmid_studio.exe"; Description: "Start Plasmid Studio"; \
  Flags: nowait postinstall skipifsilent
