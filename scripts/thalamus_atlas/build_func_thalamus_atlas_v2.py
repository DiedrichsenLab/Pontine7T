import nibabel as nb
import torch as pt
import numpy as np
import Functional_Fusion.atlas_map as am
import Functional_Fusion.dataset as ds
import HierarchBayesParcel.arrangements as arr
import HierarchBayesParcel.emissions as em
import HierarchBayesParcel.arrangements as ar
import HierarchBayesParcel.emissions as em
import HierarchBayesParcel.full_model as fm
import HierarchBayesParcel.util as ut
import matplotlib.pyplot as plt
import SUITPy as suit 
import nitools as nt 
import Functional_Fusion.plot as plot
from matplotlib.colors import ListedColormap
from scripts import decomposing_variances as dv
import plot_thalamus 

base_dir = '/Volumes/diedrichsen_data$/data/FunctionalFusion_new' 
wk_dir = '/Users/incehusain/fs_projects_7.4.1'


def build_emissions(K=58,atlas='MNISymThalamus1'):

    atlas_read, _ = am.get_atlas('MNISymThalamus1')

    P = atlas_read.P

    data, info, ds_obj = ds.get_dataset(base_dir,'MDTB',atlas=atlas, sess='ses-s1', type='CondHalf')
    cond_vec = info['cond_name']
    part_vec = info['half']
    X= ut.indicator(cond_vec)
    em_model = em.MixVMF(K=K,P=P,X=X,part_vec=part_vec)
    em_model.initialize(data=data)

    data2, info2, ds_obj2 = ds.get_dataset(base_dir,'MDTB',atlas=atlas, sess='ses-s2', type='CondHalf')
    cond_vec2 = info2['cond_name']
    part_vec2 = info2['half']
    X2= ut.indicator(cond_vec2)
    em_model2 = em.MixVMF(K=K,P=P,X=X2,part_vec=part_vec2)
    em_model2.initialize(data=data2)

    data3, info3, ds_obj3 = ds.get_dataset(base_dir,'Language',atlas=atlas, sess='ses-localizerfm', type='CondHalf')
    cond_vec3 = info3['task_name']
    part_vec3 = info3['half']
    X3= ut.indicator(cond_vec3)
    em_model3 = em.MixVMF(K=K,P=P,X=X3,part_vec=part_vec3)
    em_model3.initialize(data=data3)

    return em_model, em_model2, em_model3

def estimate_functional_atlas(K=25, n_inits=20, out_name='Prob_func_thalamus'):
    """functional parcellation of the thalamus, no anatomical prior"""
    atlas, _ = am.get_atlas('MNISymThalamus1')
    emissions = list(build_emissions(K, 'MNISymThalamus1')) 

    best_ll, best_Prob, best_V = -np.inf, None, None
    for i in range(n_inits):                          # several random starts
        pt.manual_seed(i)
        ar_model = ar.ArrangeIndependent(K=K, P=atlas.P, spatial_specific=True,
                                         remove_redundancy=False)
        for e in emissions:
            e.random_params()                         # new random starting profiles
        M = fm.FullMultiModel(ar_model, emissions)
        M.initialize()
        M, ll, _, _ = M.fit_em(iter=200, tol=0.01, fit_arrangement=True,
                               fit_emission=True, first_evidence=True)
        final_ll = float(pt.as_tensor(ll[-1]).sum())
        print(f'start {i}: log-likelihood {final_ll:.1f}')
        if final_ll > best_ll:
            best_ll = final_ll
            best_Prob = M.arrange.marginal_prob().numpy().copy()
            best_V = [e.V.clone() for e in M.emissions]

    print(f'best log-likelihood: {best_ll:.1f}')
    np.save(f"{wk_dir}/{out_name}_K{K}.npy", best_Prob)
    return best_Prob, best_V

def estimate_emission_models():
    """ Estimate emission models for dataset
    """
    atlas, _ = am.get_atlas('MNISymThalamus1')

    atlas_fname = 'group_mean_thalamus_prob_map.nii.gz'

    U = atlas.read_data(wk_dir + '/' + atlas_fname)

    non_empty = U.sum(axis=1) > 0
    U = U[non_empty]
    
    ar_model = ar.build_arrangement_model(U, prior_type='prob', atlas=atlas)
            
    emissions = build_emissions(ar_model.K,'MNISymThalamus1')
 
    M = fm.FullMultiModel(ar_model, [emissions[2]])

    # Attach the data to the model - this is done for speed
    # The data is passed as a list with on element per data set

    M.initialize() 

    M, _, _, _ = M.fit_em(iter=200, tol=0.01,
        fit_arrangement=False,fit_emission=True,first_evidence=False)

    pt.save(M.emissions[0].V,f"{wk_dir}/V_Iglesias_MDTB_ses1.pt")

def estimate_new_atlas(): 
     
     atlas, _ = am.get_atlas('MNISymThalamus1')    

     ar_model = ar.ArrangeIndependent(K=47, P=atlas.P, spatial_specific=True, remove_redundancy=False)

     emissions = build_emissions(ar_model.K,'MNISymThalamus1')

     emissions[0].V = pt.from_numpy(np.load(f"{wk_dir}/V_matrices_Nishimoto/V_group_avg.pt"))
     #emissions[1].V = pt.load(f"{wk_dir}/V_Iglesias_Nishimoto_ses2.pt")
     #emissions[2].V = pt.load(f"{wk_dir}/V_Iglesias_MDTB_ses1.pt")
     #emissions[3].V = pt.load(f"{wk_dir}/V_Iglesias_MDTB_ses2.pt")
     emissions[4].V = pt.from_numpy(np.load(f"{wk_dir}/V_matrices_Social/V_group_avg.pt"))
     #emissions[5].V = pt.load(f"{wk_dir}/V_matrices_Language/V_group_avg.pt")
     emissions[5].V = pt.from_numpy(np.load(f"{wk_dir}/V_matrices_Language/V_group_avg.pt")
)

     #for em_model in emissions:
     emissions[0].set_param_list(['kappa'])
     #emissions[1].set_param_list(['kappa'])
     #emissions[2].set_param_list(['kappa'])
     #emissions[3].set_param_list(['kappa'])
     emissions[4].set_param_list(['kappa'])
     emissions[5].set_param_list(['kappa'])
    
     M= fm.FullMultiModel(ar_model, [emissions[0], emissions[4], emissions[5]])

     M.initialize()

     M, ll, _, _ = M.fit_em(iter=200, tol=0.01,
        fit_arrangement=True,fit_emission=True,first_evidence=True)
     
     Prob = M.arrange.marginal_prob().numpy()
     np.save(f"{wk_dir}/Prob_thalamus_first-stepV_nMDTB.npy",Prob)

     return M




if __name__ == '__main__':    
    
    #Prob, V = estimate_functional_atlas(K=25, n_inits=3)    # test run; then n_inits=20



    #estimate_new_atlas()

     # Load probability

    pmap = np.load(f"{wk_dir}/Prob_func_thalamus_K25.npy")

    # Load colormap and labels #is there a .lut file I can use for the Iglesias atlas? If I did: what would this mean?
    lid,cmap_lut,names = nt.read_lut(f'{wk_dir}/thalamus_atlas.lut')

    wta = np.argmax(pmap, axis=0) 
    #wta += 1
    #wta_int32 = wta.astype(np.int32)

    mask_img = nb.load(f'{wk_dir}/thalamus_masks/thalamus_mask_thresholded_03.nii')
    mask = mask_img.get_fdata().astype(bool)

    wta_3d = np.zeros(mask.shape, dtype=np.int32)
    wta_3d[mask] = wta + 1

    display = plot_thalamus.plot_thalamus_wta(
      wta_data=wta_3d,
      mask_img = mask_img,
    bg_img=mask_img,       # or your structural Nifti
    lut_cmap=cmap_lut,
    names = names,
    z_coords=[-7,-5,-3,1,8,12,15])
    
    plt.show()
     

     
