; Capture this directory while the hook file is being included. NSIS expands
; macro bodies from the generated installer script, where __FILEDIR__ differs.
!define PFFT_HOOK_DIR "${__FILEDIR__}"

!macro NSIS_HOOK_POSTINSTALL
  ; Copy the exact approved ICO into a deterministic install location. This
  ; avoids depending on Tauri's resource-folder layout or Explorer's EXE icon.
  SetOutPath "$INSTDIR\resources"
  File /oname=icon.ico "${PFFT_HOOK_DIR}\..\icons\icon.ico"

  ; Make both shortcuts use that standalone approved ICO.
  CreateDirectory "$SMPROGRAMS\Pfft!"
  CreateShortcut "$SMPROGRAMS\Pfft!\Pfft!.lnk" "$INSTDIR\pop.exe" "" "$INSTDIR\resources\icon.ico" 0
  CreateShortcut "$DESKTOP\Pfft!.lnk" "$INSTDIR\pop.exe" "" "$INSTDIR\resources\icon.ico" 0

  ; Notify Explorer that the shortcut/icon associations have changed.
  System::Call 'shell32::SHChangeNotify(i 0x08000000, i 0, p 0, p 0)'
!macroend
