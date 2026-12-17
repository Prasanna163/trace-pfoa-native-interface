"""ES&T 4-panel MD figure (v1.0).  Runs 15_simulations/setup/45_md_figure.py unchanged in memory, with the panels
re-mapped to a 2x2 grid (contacts, profiles, mean-field gap, pressure).  The tilt and lifetime panels stay in the
SI (the original 6-panel figure).  Adds the neutral-PFOA pressures (runs N09-N49) to the pressure panel when
runs/neutral_eos.txt exists.  -> ../figures/fig_md_4panel.pdf/.png"""
import os, re
import numpy as np
SET = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "15_simulations", "setup"))
OUTD = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
src = open(os.path.join(SET, "45_md_figure.py"), encoding="utf-8").read()
sub = [('fig, ax = plt.subplots(2, 3, figsize=(7.2, 5.0))',
        'fig, _a = plt.subplots(2, 2, figsize=(7.0, 5.6))\n_d = plt.figure().subplots(1, 2)\n'
        'ax = np.array([[_d[0], _a[0, 0], _a[0, 1]], [_a[1, 0], _a[1, 1], _d[1]]], dtype=object)'),
       ('plt.rcParams.update({"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5, "legend.fontsize": 6,\n                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,',
        'plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5, "legend.fontsize": 8,\n                     "xtick.labelsize": 8, "ytick.labelsize": 8,'),
       ('fontsize=5.2, handlelength', 'fontsize=7, handlelength'), ('fontsize=5.2, color="#15803d"', 'fontsize=7, color="#15803d"'),
       ('fontsize=5.2, color="#b45309"', 'fontsize=7, color="#b45309"'),
       ('tag(a, "b")', 'tag(a, "a")'), ('tag(a, "c")', 'tag(a, "b")'), ('tag(a, "d")', 'tag(a, "c")'), ('tag(a, "e")', 'tag(a, "d")'),
       ('fig.tight_layout(w_pad=1.2, h_pad=1.4)', 'NEUTRAL_HOOK\nfig.tight_layout(w_pad=1.6, h_pad=1.6)'),
       ('os.path.join(HERE, "figures", f"fig_md_coverage.{ext}")', 'os.path.join(OUTD, f"fig_md_4panel.{ext}")')]
for a, b in sub:
    assert a in src, a
    src = src.replace(a, b)
neutral = '''
_f = os.path.join(HERE, "runs", "neutral_eos.txt")
if os.path.exists(_f):
    _r = [l.split() for l in open(_f).read().splitlines() if re.match(r"^N\\d\\d ", l)]
    if _r:
        _a[1, 1].errorbar([float(x[1]) for x in _r], [float(x[3]) for x in _r], yerr=[float(x[4]) for x in _r],
                          fmt="^", color="#0f766e", ms=4, capsize=2, label="neutral PFOA (10 ns)")
        _a[1, 1].set_ylim(min(-9, 1.2 * min(float(x[3]) - float(x[4]) for x in _r)), max(29, 1.1 * max(float(x[3]) for x in _r)))
        _a[1, 1].axhline(0, color="0.6", lw=0.6, zorder=0)
        _a[1, 1].set_xlim(-0.05, max(2.6, 1.05 * max(float(x[1]) for x in _r)))
        _a[1, 1].legend(frameon=False, loc="upper left", fontsize=7, handlelength=1.6, labelspacing=0.3)
'''
src = src.replace("NEUTRAL_HOOK", neutral)
g = {"__file__": os.path.join(SET, "45_md_figure.py"), "__name__": "__main__", "OUTD": OUTD}
exec(compile(src, "45_md_figure(4panel)", "exec"), g)
