"""Language of the Qt window (English / Bahasa Indonesia).

The texts of the window are written in English. For Indonesian every text that is found in a dictionary is replaced; a text that has
no translation stays in English (the same rule as the web version). The dictionaries are
  assets/qt_i18n_id.json            texts of the window and its dialogs
  <R code>/www/i18n_id.json         the dictionary of the web version (module and tab names, shared words)
The original English text of each widget is kept, so switching back to English restores it. Widgets and windows that appear later
(a dialog) are translated when they are shown, and a timer catches texts that the program changes (the status line, tab titles).
Texts with a number inside (for example "3 file(s) in 2 sample(s)") are not in the dictionary and stay in English.
"""
import json
import re
import sys
from pathlib import Path

from PySide6.QtCore import QEvent, QModelIndex, QObject, QTimer, Qt
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (QAbstractButton, QApplication, QDockWidget, QGroupBox, QLabel, QLineEdit, QMenu, QTabBar, QTreeWidget,
                               QTreeWidgetItem, QWidget)

_PROP = "_sg_en_"            # dynamic property: the English text of the widget, per kind of text
_ROLE = Qt.UserRole + 77     # item data: the English text of a tree item
LANGS = {"en": "English", "id": "Bahasa Indonesia"}
_lang = "en"
_dict = {}
_pats = []
_loaded = False


def _assets() -> Path:
    base = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parent.parent))
    p = base / "sangerly" / "assets" / "qt_i18n_id.json"
    return p if p.exists() else Path(__file__).resolve().parent / "assets" / "qt_i18n_id.json"


def _load():
    global _loaded, _dict, _pats
    if _loaded:
        return
    _loaded = True
    d = {}
    try:                                                   # the web dictionary first, so the window's own texts win
        from .rbridge import find_project_root
        root = find_project_root()
        if root:
            w = json.loads((Path(root) / "www" / "i18n_id.json").read_text(encoding="utf-8"))
            d.update(w.get("dict", {}))
            _pats = [(re.compile(a), b) for a, b in w.get("patterns", []) if isinstance(a, str)]
    except Exception:                                      # noqa: BLE001 - the window works without it
        pass
    try:
        d.update(json.loads(_assets().read_text(encoding="utf-8")))
    except Exception:                                      # noqa: BLE001
        pass
    _dict = d


def lang() -> str:
    return _lang


def tr(text: str) -> str:
    """The Indonesian text of `text`, or `text` itself (English mode, or no translation)."""
    return _id(text) if _lang == "id" else text


def _id(text: str) -> str:
    """The Indonesian text of `text` whatever the language is now (used to recognise a text that the program did not change)."""
    if not text:
        return text
    _load()
    t = _dict.get(text)
    if t:
        return t
    s = text.strip()
    if s and s != text and _dict.get(s):                   # keep leading / trailing spaces
        return text.replace(s, _dict[s], 1)
    for sep in (" – ", " - "):                             # "Primer mining and design – Design"
        if sep in text:
            parts = text.split(sep)
            out = [(_dict.get(p) or p) for p in parts]
            if out != parts:
                return sep.join(out)
    for rx, rep in _pats:
        if rx.search(text):
            return rx.sub(rep.replace("$", "\\"), text, count=1)
    if "&" in text and _dict.get(text.replace("&", "", 1)):        # a menu text with a mnemonic
        return _dict[text.replace("&", "", 1)]
    return text


def _sync(obj, key, cur, setter):
    """Translate one text of a widget. The first English text is kept; a text that the program has set since is taken as the new original."""
    orig = obj.property(key)
    if orig is None or cur not in (orig, _id(orig)):
        orig = cur
    obj.setProperty(key, orig)
    new = tr(orig)
    if new != cur:
        setter(new)


def _widget(w: QWidget):
    if w.isWindow() and w.windowTitle():
        _sync(w, _PROP + "wt", w.windowTitle(), w.setWindowTitle)
    if w.toolTip():
        _sync(w, _PROP + "tt", w.toolTip(), w.setToolTip)
    if isinstance(w, QMenu):
        _sync(w, _PROP + "mt", w.title(), w.setTitle)
    if isinstance(w, QGroupBox):
        _sync(w, _PROP + "gt", w.title(), w.setTitle)
    if isinstance(w, (QLabel, QAbstractButton)):
        if isinstance(w, QLabel) and w.textFormat() == Qt.RichText and "<" in w.text():
            pass                                            # rich text with tags is left alone
        elif w.text():
            _sync(w, _PROP + "tx", w.text(), w.setText)
    if isinstance(w, QLineEdit) and w.placeholderText():
        _sync(w, _PROP + "ph", w.placeholderText(), w.setPlaceholderText)
    if isinstance(w, QTabBar):
        for i in range(w.count()):
            cur = w.tabText(i)
            key = f"{_PROP}tab{i}"
            orig = w.property(key)
            if orig is None or cur not in (orig, _id(orig)):
                orig = cur
            w.setProperty(key, orig)
            new = tr(orig)
            if new != cur:
                w.setTabText(i, new)
    if isinstance(w, QTreeWidget):
        def walk(it: QTreeWidgetItem):
            cur = it.text(0)
            orig = it.data(0, _ROLE)
            if orig is None or cur not in (orig, _id(orig)):
                orig = cur
            it.setData(0, _ROLE, orig)
            new = tr(orig)
            if new != cur:
                it.setText(0, new)
            for j in range(it.childCount()):
                walk(it.child(j))
        for i in range(w.topLevelItemCount()):
            walk(w.topLevelItem(i))
    if isinstance(w, QDockWidget) and w.windowTitle():
        _sync(w, _PROP + "dk", w.windowTitle(), w.setWindowTitle)


def retranslate(root: QWidget):
    """Translate (or restore) the texts of `root` and everything in it, including the menu actions."""
    if root is None:
        return
    for w in [root] + root.findChildren(QWidget):
        try:
            _widget(w)
        except RuntimeError:                                # the widget was deleted meanwhile
            pass
    for a in root.findChildren(QAction):
        try:
            if a.text():
                _sync(a, _PROP + "at", a.text(), a.setText)
            if a.toolTip() and a.toolTip() != a.text().replace("&", ""):
                _sync(a, _PROP + "att", a.toolTip(), a.setToolTip)
        except RuntimeError:
            pass


def retranslate_all():
    for w in QApplication.topLevelWidgets():
        retranslate(w)


class _Watcher(QObject):
    """Translates a window when it is shown (dialogs open later) and every 1.5 s while the language is Indonesian."""
    def __init__(self, app):
        super().__init__(app)
        app.installEventFilter(self)
        self.timer = QTimer(self)
        self.timer.setInterval(1500)
        self.timer.timeout.connect(lambda: retranslate_all() if _lang == "id" else None)
        self.timer.start()

    def eventFilter(self, obj, ev):                        # noqa: N802
        if _lang == "id" and ev.type() == QEvent.Show and isinstance(obj, QWidget) and obj.isWindow():
            QTimer.singleShot(0, lambda o=obj: retranslate(o))
        return False


_watcher = None


def install(app=None):
    global _watcher
    app = app or QApplication.instance()
    if app is not None and _watcher is None:
        _watcher = _Watcher(app)


def set_lang(code: str):
    global _lang
    _lang = code if code in LANGS else "en"
    install()
    retranslate_all()
