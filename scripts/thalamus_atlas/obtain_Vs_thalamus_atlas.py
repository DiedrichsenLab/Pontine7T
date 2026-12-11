import numpy as np 
import nibabel as nb
import Functional_Fusion.dataset as ds
import numpy as np
import nibabel as nb
import Functional_Fusion.atlas_map as am
import torch as pt

wk_dir = '/Volumes/diedrichsen_data$/data/Cerebellum/Pontine7T/freesurfer_thalamus'
base_dir = '/Volumes/diedrichsen_data$/data/FunctionalFusion_new' 

def get_Vs(subj =['sub-01'], dataset = 'Language', session = 'ses-localizerfm', map_file_template = "{wk_dir}/{dataset}_pseg/{sub}/{sub}_4d_thalamus_prob_map.nii.gz", map_type='subj'):

    for sub in subj:
        map_file = map_file_template.format(wk_dir = wk_dir, dataset=dataset, sub=sub)

    #weighted average of data times the probability maps to get V matrices of size Tasks x Parcels 

    
        data, info, ds_obj = ds.get_dataset(base_dir, dataset ,atlas='MNISymThalamus1', 
                                            sess=session, 
                                            subj=[sub], 
                                            type='CondHalf')
        
        atlas, _ = am.get_atlas('MNISymThalamus1')
        
        map_img = nb.load(map_file)
        map_data = atlas.read_data(map_img) 
        
        Vs = data[0] @ map_data.T
        
        parcel_weight_sums_subj = map_data.sum(axis=1)
        parcel_weight_sums_subj[parcel_weight_sums_subj == 0] = 1
        
        Vs_avg = Vs/ parcel_weight_sums_subj  
        
        #pt.save(Vs_avg,f"{wk_dir}/V_matrices/V_{map_type}_{subj}_unnorm.pt")
        
        col_norms = np.linalg.norm(Vs_avg, axis=0)
        col_norms[col_norms == 0] = 1
        Vs_subj_normalized = Vs_avg / col_norms
        
        pt.save(Vs_subj_normalized,f"{wk_dir}/V_matrices_{dataset}/V_CondHalf_{sub}_{session}_{map_type}_norm.pt")

def get_Vs_from_data(data, map_file):
    atlas, _ = am.get_atlas('MNISymThalamus1')
    map_img = nb.load(map_file)
    map_data = atlas.read_data(map_img)
    
    Vs_list = []
    
    for subj_idx in range(data.shape[0]):
        subj_data = data[subj_idx]
        Vs = subj_data @ map_data.T
        
        parcel_weight_sums = map_data.sum(axis=1)
        parcel_weight_sums[parcel_weight_sums == 0] = 1
        Vs_avg = Vs / parcel_weight_sums
        
        col_norms = np.linalg.norm(Vs_avg, axis=0)
        col_norms[col_norms == 0] = 1
        Vs_subj_normalized = Vs_avg / col_norms
        
        Vs_list.append(Vs_subj_normalized)
        
    return np.stack(Vs_list, axis=0)

if __name__ == '__main__':

    Vs = get_Vs(subj = ['sub-01', 'sub-02','sub-03', 'sub-04', 'sub-06', 'sub-07', 'sub-08', 'sub-09', 'sub-10', 
                        'sub-12', 'sub-13', 'sub-14', 'sub-15', 'sub-16', 'sub-17', 'sub-18', 'sub-19'], 
                dataset = 'Language', 
                session = 'ses-localizerfm',
                map_file_template= f"{wk_dir}/107_group_mean_thalamus_prob_map.nii.gz",
                map_type='group')
    
    #for running the group map, just add map_file_template="{wk_dir}/67_group_mean_thalamus_prob_map.nii.gz" 