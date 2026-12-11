import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
import Functional_Fusion.dataset as ds

plt.style.use('default')

# ----------------------------- SETTINGS ------------------------------------
base_dir = '/Volumes/diedrichsen_data$/data/FunctionalFusion_new'
atlas_x = 'MNISymPontine1'        # region on the x-axis  (use your exact atlas name)
atlas_y = 'MNISymCereb2'          # region on the y-axis
label_x = 'pontine nuclei'        # axis labels
label_y = 'cerebellar cortex'
rest = 'rest'                     # task_code of the rest regressor
# ---------------------------------------------------------------------------

dataset = ds.DataSetNative(base_dir + '/Olive')


def task_minus_rest(atlas_name):
    """One value per subject and task: ROI mean of (task - rest), averaged over runs"""
    rows = []
    for s in dataset.get_participants().participant_id:
        d, inf = dataset.get_data(space=atlas_name, ses_id='ses-s1', type='CondRun', subj=[s])
        inf = inf.assign(roi=np.nanmean(d[0], axis=1))                 # mean over the region's voxels
        wide = inf.pivot_table(index='run', columns='task_code', values='roi')
        diff = wide.drop(columns=rest).sub(wide[rest], axis=0)         # task - rest per run
        m = diff.mean(axis=0)                                          # average over runs
        rows.append(pd.DataFrame({'subj_id': s, 'task': m.index, 'value': m.values}))
    return pd.concat(rows, ignore_index=True)


X = task_minus_rest(atlas_x).rename(columns={'value': 'x'})
Y = task_minus_rest(atlas_y).rename(columns={'value': 'y'})
B = X.merge(Y, on=['subj_id', 'task'])

# ---- one panel per subject, plus a group panel (mean across subjects) ----
G = B.groupby('task', as_index=False)[['x', 'y']].mean()
panels = [(s, B[B.subj_id == s]) for s in B.subj_id.unique()] + [('group mean', G)]

ncol = 3
nrow = int(np.ceil(len(panels) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(5 * ncol, 4.5 * nrow))
axes = np.atleast_1d(axes).ravel()

results = []
for ax, (name, x) in zip(axes, panels):
    ax.scatter(x.x, x.y, color='#7B4FB8', s=35, zorder=3)
    for _, rr in x.iterrows():
        ax.annotate(rr.task, (rr.x, rr.y), fontsize=7, textcoords='offset points', xytext=(4, 3))
    if len(x) > 2:
        k, c0 = np.polyfit(x.x, x.y, 1)                                # best-fit line
        xs = np.linspace(x.x.min(), x.x.max(), 20)
        ax.plot(xs, k * xs + c0, color='0.3', lw=1.5)
        r, p = stats.pearsonr(x.x, x.y)
        results.append({'panel': name, 'r': r, 'p': p, 'slope': k, 'n_tasks': len(x)})
        ax.set_title(f'{name}   r = {r:.2f}, p = {p:.3f}', fontsize=10)
    else:
        ax.set_title(name, fontsize=10)
    ax.axhline(0, color='0.8', lw=0.8, zorder=0)
    ax.axvline(0, color='0.8', lw=0.8, zorder=0)
    ax.set_xlabel(f'{label_x}: task - rest (prewhitened beta)')
    ax.set_ylabel(f'{label_y}: task - rest (prewhitened beta)')

for ax in axes[len(panels):]:
    ax.set_visible(False)
fig.suptitle(f'Task activation relative to rest: {label_y} vs {label_x} (each dot = one task)', fontsize=12)
plt.tight_layout()
plt.show()

R = pd.DataFrame(results)
print(R.round(3).to_string(index=False))

# group test: are the per-subject correlations different from 0? (Fisher z)
z = np.arctanh(R[R.panel != 'group mean'].r)
t, p = stats.ttest_1samp(z, 0)
print(f'per-subject correlations: mean r = {np.tanh(z.mean()):.2f}, t({len(z)-1}) = {t:.2f}, p = {p:.3f}')