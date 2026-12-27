import glob as _glob, os, pathlib
_plugins=os.environ.get("CS_PLUGINS") or os.environ.get("HOME","")+"/.claude/plugins/synced/*"
try: exec(pathlib.Path(max([f for f in _glob.glob(_plugins+"/claude-science*/skills/sci-core-figure-style/kernel.py")],key=os.path.getctime)).read_text(encoding="utf-8"))
except Exception as e:
    print('figure helpers not loaded'); apply_figure_style=lambda **k:None; panel_letter=check_figure=lambda *a,**k:None
