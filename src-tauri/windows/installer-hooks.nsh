!macro NSIS_HOOK_POSTINSTALL
  ; Do not rely on Explorer extracting the executable's icon or reusing a
  ; cached icon for an older Pfft! installation. Point both shortcuts at the
  ; standalone, app-owned ICO installed with this package.
  CreateDirectory "$SMPROGRAMS\Pfft!"
  CreateShortcut "$SMPROGRAMS\Pfft!\Pfft!.lnk" "$INSTDIR\pop.exe" "" "$INSTDIR\resources\icons\icon.ico" 0
  CreateShortcut "$DESKTOP\Pfft!.lnk" "$INSTDIR\pop.exe" "" "$INSTDIR\resources\icons\icon.ico" 0

  ; Notify Explorer that the shortcut/icon associations have changed.
  System::Call 'shell32::SHChangeNotify(i 0x08000000, i 0, p 0, p 0)'
!macroend
