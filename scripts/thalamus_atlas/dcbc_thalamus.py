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

# ---- settings ----------------------------------------------------------
base_dir = '/Volumes/diedrichsen_data$/data/FunctionalFusion_new'
wk_dir = '/Volumes/diedrichsen_data$/data/Cerebellum/Pontine7T/freesurfer_thalamus'
dataset, session = 'Language', 'ses-localizerfm'
#subs = ['sub-01', 'sub-02', 'sub-03', 'sub-04', 'sub-06', 'sub-07', 'sub-08', 'sub-09', 'sub-10',
 #       'sub-12', 'sub-13', 'sub-14', 'sub-15', 'sub-16', 'sub-17', 'sub-18', 'sub-19']

subs = ['sub-01']
 
group_map_file = f'{wk_dir}/107_group_mean_thalamus_prob_map.nii.gz'
subj_map_template = '{wk_dir}/{dataset}_pseg/{sub}/{sub}_4d_thalamus_prob_map.nii.gz'

max_dist = 25        # mm; the thalamus is small, so pairs further apart than this are not used
bin_width = 2.5      # mm; about the functional voxel size (2.3 mm)
min_prob = 0       
subsample = False     # keep every 2nd voxel in each direction (1/8 of voxels) to save memory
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

# ---- DCBC per subject --------------------------------------------------
rows = []
for sub in subs:
    data, info, _ = ds.get_dataset(base_dir, dataset, atlas='MNISymThalamus1', sess=session,
                                   subj=[sub], type='CondHalf')
    Y = data[0]                                                   # conditions x voxels
    assert Y.shape[1] == xyz.shape[1], (Y.shape, xyz.shape)

    lab_g, in_g = hard_labels(group_map_file, xyz)
    lab_i, in_i = hard_labels(subj_map_template.format(wk_dir=wk_dir, dataset=dataset, sub=sub), xyz)

    # same voxels for both parcellations: inside thalamus in both maps, and no missing data
    keep = in_g & in_i & ~np.isnan(Y).any(axis=0)
    if subsample:
        keep &= (ijk % 2 == 0).all(axis=0)
    coords = xyz[:, keep].T                                       # P x 3

    # distances; pairs in opposite hemispheres set beyond max_dist so they are not used
    dist = ut.compute_dist(coords, backend=backend)
    side = np.sign(coords[:, 0])
    dist[side[:, None] != side[None, :]] = 100

    func = Y[:, keep]
    for name, lab in [('group', lab_g), ('individual', lab_i)]:
        D = compute_DCBC(maxDist=max_dist, binWidth=bin_width, parcellation=lab[keep],
                            dist=dist, func=func.T, backend=backend)
        rows.append({'subj_id': sub, 'atlas': name, 'dcbc': float(D['DCBC']),
                     'n_voxels': int(keep.sum()), 'n_parcels': len(np.unique(lab[keep]))})
    print(sub, 'voxels:', keep.sum(), ' DCBC group / individual:',
          round(rows[-2]['dcbc'], 4), round(rows[-1]['dcbc'], 4))

R = pd.DataFrame(rows)
print(R)
R.to_csv('dcbc_thalamus.tsv', sep='\t', index=False)             # new file, in the folder you run from

# ---- statistics ---------------------------------------------------------
W = R.pivot(index='subj_id', columns='atlas', values='dcbc')
print(W.describe().round(4))
for a in ['group', 'individual']:
    print(a, 'vs 0:', stats.ttest_1samp(W[a], 0))
print('individual vs group (paired):', stats.ttest_rel(W.individual, W.group))

# ---- plot ----------------------------------------------------------------
fig, ax = plt.subplots(figsize=(4, 5))
order = ['group', 'individual']
sns.barplot(data=R, x='atlas', y='dcbc', order=order, errorbar='se',
            palette=['#0072B2', '#E69F00'], ax=ax)
for s, g in W.iterrows():                                        # one grey line per subject
    ax.plot([0, 1], [g.group, g.individual], color='grey', lw=0.8, alpha=0.6, zorder=2)
sns.stripplot(data=R, x='atlas', y='dcbc', order=order, color='black', size=4,
              jitter=False, ax=ax, zorder=3)
ax.axhline(0, color='black', ls='--', lw=1)
ax.set_xticklabels(['group anatomical\n(107 subjects)', 'individual\nanatomical'])
ax.set_xlabel('')
ax.set_ylabel('DCBC')
ax.set_title(f'Thalamic nuclei boundaries: {dataset}')
ax.spines[['top', 'right']].set_visible(False)
plt.tight_layout()
plt.show()