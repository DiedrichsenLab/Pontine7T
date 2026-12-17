# DCBC: do the anatomical thalamic nuclei boundaries align with functional boundaries?
# Compares the 107-subject group anatomical map with each subject's own anatomical map,
# evaluated on the same functional data and the same voxels for each subject.

import numpy as np
import pandas as pd
import nibabel as nb
import nitools as nt
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
#import ProbabilisticParcellation.util as ut
import DCBC.utilities as ut
import Functional_Fusion.dataset as ds
import Functional_Fusion.atlas_map as am
from DCBC.dcbc import compute_DCBC 


plt.style.use('default')

base_dir = '/Volumes/diedrichsen_data$/data/FunctionalFusion_new'
wk_dir = '/Volumes/diedrichsen_data$/data/Cerebellum/Pontine7T/freesurfer_thalamus'
dataset, session = 'Social', 'ses-social'

subs = ['sub-03', 'sub-04', 'sub-05', 'sub-07', 'sub-08', 'sub-09', 'sub-10',
        'sub-11', 'sub-12', 'sub-13', 'sub-14', 'sub-16', 'sub-17', 'sub-18', 'sub-19',
        'sub-20', 'sub-21', 'sub-22', 'sub-24', 'sub-25', 'sub-26', 'sub-27']

#subs = ['sub-01']

group_map_file = f'{wk_dir}/107_group_mean_thalamus_prob_map.nii.gz'
subj_map_template = '{wk_dir}/{dataset}_pseg/{sub}/{sub}_4d_thalamus_prob_map.nii.gz'
func_map_file = f'{wk_dir}/atlases/Prob_func_thalamus_K25.npy'

max_dist = 25        
bin_width = 2.5     
min_prob = 0       
subsample = False     # save memory/ check code
backend = 'numpy'

atlas_obj, _ = am.get_atlas("MNISymThalamus1")
xyz = atlas_obj.world            # 3 x P MNI coordinates (for sampling the maps)
ijk = atlas_obj.vox              # 3 x P voxel indices (only used for subsampling)

def hard_labels(map_file, xyz):
    """probabilistic 4D map -> one label (1..50) per voxel, plus an 'inside thalamus' mask"""
    prob = np.nan_to_num(nt.sample_image(nb.load(map_file), xyz[0], xyz[1], xyz[2], 0))  # P x 50
    if prob.shape[0] != xyz.shape[1]:
        prob = prob.T
    labels = prob.argmax(axis=1) + 1
    inside = prob.sum(axis=1) > min_prob
    return labels, inside

Prob_func = np.load(func_map_file)                 # K x P
assert Prob_func.shape[1] == xyz.shape[1], (Prob_func.shape, xyz.shape)
lab_f = Prob_func.argmax(axis=0) + 1               # one functional parcel per voxel
lab_g, in_g = hard_labels(group_map_file, xyz)

parcellations = ['individual', 'group', 'functional']

# dcbc
curves = [] #for distance vs correlation plots
rows = []
for sub in subs:
    data, info, _ = ds.get_dataset(base_dir, dataset, atlas='MNISymThalamus1', sess=session,
                                   subj=[sub], type='CondHalf')
    info = info.reset_index(drop=True)
    halves = np.unique(info.half)
    shared = set(info.cond_code[info.half == halves[0]]) & set(info.cond_code[info.half == halves[1]])
    use = info.cond_code.isin(shared).values        # drops conditions present in only one half
    Y = data[0][use]                                                    
    assert Y.shape[1] == xyz.shape[1], (Y.shape, xyz.shape)

    lab_i, in_i = hard_labels(subj_map_template.format(wk_dir=wk_dir, dataset=dataset, sub=sub), xyz)

    # same voxels for both parcellations: inside thalamus in both maps, and no missing data
    keep = in_g & in_i & ~np.isnan(Y).any(axis=0)
    if subsample:
        keep &= (ijk % 2 == 0).all(axis=0)
    coords = xyz[:, keep].T                                       

    # distances; pairs in opposite hemispheres set beyond max_dist so they are not used
    dist = ut.compute_dist(coords, backend=backend)
    side = np.sign(coords[:, 0])
    dist[side[:, None] != side[None, :]] = 100

    func = Y[:, keep]
    for name, lab in [('group', lab_g), ('individual', lab_i), ('functional', lab_f)]:
        D = compute_DCBC(maxDist=max_dist, binWidth=bin_width, parcellation=lab[keep],
                            dist=dist, func=func.T, backend=backend)
        rows.append({'subj_id': sub, 'atlas': name, 'dcbc': float(D['DCBC']),
                     'n_voxels': int(keep.sum()), 'n_parcels': len(np.unique(lab[keep]))})
        curves.append({'subj_id': sub, 'atlas': name,
                       'within':    np.asarray(D['corr_within']).ravel(),
                       'between':   np.asarray(D['corr_between']).ravel(),
                       'n_within':  np.asarray(D['num_within']).ravel(),
                       'n_between': np.asarray(D['num_between']).ravel()})
    print(sub, 'voxels:', keep.sum(), ' DCBC group / individual / functional:',
      *[round(r['dcbc'], 4) for r in rows[-3:]])
    
R = pd.DataFrame(rows)

#for correlation vs distance curves

bins = (np.arange(len(curves[0]['within'])) + 0.5) * bin_width
fig, axes = plt.subplots(1, 3, figsize=(15, 4), sharey=True)
for ax, a in zip(axes, parcellations):
    C = [c for c in curves if c['atlas'] == a]
    for c in C:
        ax.plot(bins, c['within'], color='#0072B2', alpha=0.25, lw=0.8)
        ax.plot(bins, c['between'], color='#D55E00', alpha=0.25, lw=0.8)
    ax.plot(bins, np.nanmean([c['within'] for c in C], axis=0), color='#0072B2', lw=2.5, label='within parcel')
    ax.plot(bins, np.nanmean([c['between'] for c in C], axis=0), color='#D55E00', lw=2.5, label='between parcels')
    ax.set_title(f'{a} parcellation')
    ax.set_xlabel('distance (mm)')
axes[0].set_ylabel('mean correlation')
axes[0].legend(frameon=False)
fig.suptitle(f'{dataset}: correlation vs distance')
plt.tight_layout()
plt.show()

#end 

print(R)
R.to_csv('dcbc_func_thalamus_Social.tsv', sep='\t', index=False)

# stats
W = R.pivot(index='subj_id', columns='atlas', values='dcbc')[parcellations]
print(W.describe().round(4))
for a in parcellations:
    t, p = stats.ttest_1samp(W[a], 0)
    print(f'{a} vs 0: t({len(W)-1}) = {t:.2f}, p = {p:.4f}')
for a in ['individual', 'group']:
    t, p = stats.ttest_rel(W.functional, W[a])
    print(f'functional vs {a} (paired): t({len(W)-1}) = {t:.2f}, p = {p:.4f}')
t, p = stats.ttest_rel(W.individual, W.group)
print(f'individual vs group (paired): t({len(W)-1}) = {t:.2f}, p = {p:.4f}')

# plot
fig, ax = plt.subplots(figsize=(5.5, 5))
sns.barplot(data=R, x='atlas', y='dcbc', order=parcellations, hue='atlas', hue_order=parcellations,
            legend=False, errorbar='se', palette=['#E69F00', '#0072B2', '#009E73'], ax=ax)
off = np.random.default_rng(0).permutation(np.linspace(-0.12, 0.12, len(W)))
for o, (_, g) in zip(off, W.iterrows()):                          # one grey line per subject
    x = np.arange(len(parcellations)) + o
    ax.plot(x, g[parcellations].values, color='grey', lw=0.8, alpha=0.6, zorder=2)
    ax.scatter(x, g[parcellations].values, color='black', s=18, zorder=3)
ax.axhline(0, color='black', ls='--', lw=1)
ax.set_xticks(range(len(parcellations)))
ax.set_xticklabels(['subject\nanatomical', 'group\nanatomical', 'functional'])
ax.set_xlabel('')
ax.set_ylabel('DCBC')
ax.set_title(f'Thalamic parcellation boundaries: {dataset}')
ax.spines[['top', 'right']].set_visible(False)
plt.tight_layout()
plt.show()