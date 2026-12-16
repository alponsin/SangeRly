import sys
from PySide6.QtCore import QCoreApplication
from PySide6.QtWidgets import QApplication
from sangerly import APP_NAME, theme
from sangerly.mainwindow import MainWindow
from sangerly.rbridge import RBridge
from sangerly.webhost import ShinyHost


def main():
    QCoreApplication.setOrganizationName("Sangerly"); QCoreApplication.setApplicationName(APP_NAME)
    if sys.platform == "win32":                       # own taskbar icon instead of the Python one
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("Sangerly.App")
        except Exception:
            pass
    app = QApplication(sys.argv)
    app.setWindowIcon(theme.app_icon())
    theme.apply(app)
    bridge = RBridge()
    host = ShinyHost(bridge)
    win = MainWindow(bridge, host)
    win.show()
    bridge.start()          # small R worker: groups the .ab1 file names into samples for the New assembly dialog
    host.start()            # the Shiny tools (every module) shown in the Workspace
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
