/*******************************************************************************
**
**  THIS CODE AND INFORMATION IS PROVIDED "AS IS" WITHOUT WARRANTY OF ANY KIND,
**  EITHER EXPRESSED OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE IMPLIED
**  WARRANTIES OF MERCHANTABILITY AND/OR FITNESS FOR A PARTICULAR PURPOSE.
**
**  Copyright (c) 2004 CTI Concorde Microsystems, LLC. All Rights Reserved.
**
********************************************************************************
**
**  Original Author:
**
**  Description:
**
**   $Archive:   //CMSServer/PVCS/CCM/archives/Projects/Common/hist/hist_data.c-arc  $
**  $Workfile:   hist_data.c  $
**    $Author:   newport  $
**  $Revision:   1.1  $
**      $Date:   Apr 05 2005 14:25:54  $
**   $Modtime:   Mar 11 2005 09:38:34  $
**
*******************************************************************************/


/*

   hist_data.c
   
    This file contains various subroutines associated with the histogramming 
   data structures.
   
   NOTE: microPET is a registered trademark of Concorde Microsystems, Inc.
   
    The routines contained within this file are:

            main


*/

#define HIST_DATA_ROUTINES

/*   Include header for "support". Note that ALL globals and 
    structures are defined in this header file. */
#include "hist.h"
//#include "float.h"


/* init_hist_data

     Subroutine which "initializes" the histogram data 
    structure, "phist_data". The initialization is essentially 
    setting all of the pointers to "NULL". 
 
*/

int init_hist_data(pHist_Data phist_data)
{
    
    /* Check that "phist_data" is "real" */
    if (phist_data == NULL) return(FAILURE);
    /* Pointers for Z elements information */
    phist_data->z_elems = NULL;         /* Number of Z elements per segment */
    phist_data->del_z = NULL;           /* Total of Z elements UP TO segment */
    /* Pointers for crystal and block histograms - normalization stuff
       in particular, the component-based normalization */
    phist_data->crys_hist = NULL;       /* Crystal histogram array */
    phist_data->blk_hist = NULL;        /* Block histogram array */
    phist_data->blk_avg = NULL;         /* "Average" of block histogram array */
    phist_data->crys_inter = NULL;      /* Crystal interference array */
    phist_data->crys_avg = NULL;        /* "Average" of crystal interference */
    phist_data->bucket_hist = NULL;     /* Bucket histograms for TX verify */
    phist_data->geom_profile = NULL;    /* Geometric profile histogram */
    /* Pointers for the "mean" counts for normalization */
    phist_data->avg_theta_cnt = NULL;   /* "Average" counts in each theta */
    phist_data->avg_Z_cnt = NULL;       /* "Average" counts in each plane */
    phist_data->avg_seg_cnt = NULL;     /* "Average" counts in each segment */
    /* Pointer for the "dwell time" for rotating src acquisitions */
    phist_data->dwell_time = NULL;      /* "Dwell time" histogram - similar to efficiency */
    phist_data->dwell_counts = NULL;    /* "Dwell counts" histogram - similar to efficiency */
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    phist_data->r_offset = NULL;    /* Radial offset */
    phist_data->theta_offset = NULL;/* Angular offset */
    phist_data->rt_offset = NULL;   /* "Both" radial and angular offset */
    phist_data->sino_offset = NULL; /* Sinogram offset */
    /* Pointers for singles rates and number of samples */
    phist_data->ptsrc_corr = NULL;      /* Point source correction array */
    phist_data->singles_samples = NULL; /* Number of singles samples */
    phist_data->singles = NULL;         /* Total singles per block */
    phist_data->current_singles = NULL;     /* "Last" singles sample per block */
    phist_data->raw_singles_samples = NULL; /* Number of "raw" singles samples */
    phist_data->raw_singles = NULL;         /* Total "raw" singles per block */
    phist_data->current_raw_singles = NULL; /* "Last" "raw" singles sample per block */
    phist_data->deadtime_samples = 0;       /* Number of deadtime samples */
    phist_data->current_deadtime = 0.0F;    /* "Last" deadtime calculation */
    phist_data->deadtime = 0.0F;            /* Current deadtime total from samples */
    phist_data->deadtime_delays = NULL; /* Deadtime delays */
    /* Pointer for continuous bed motion information */
    phist_data->cbm_plane_start = NULL;     /* Start times for cont. bed motion planes */
        /* Current plane offset in sinograms for cont. bed motion */
    phist_data->cbm_plane_offset = NULL;
    phist_data->cbm_plane_LORs = NULL;        /* Number of LORs per plane */
    phist_data->cbm_total_LORs = NULL;        /* Current total of LORs for each sampled plane */
    phist_data->cbm_step_count = NULL;        /* Total number of steps for each sampled plane */
    phist_data->cbm_output_planes = NULL;   /* Planes that have been written to disk during CBM */
    phist_data->cbm_in_sino = NULL;         /* Input sinogram for cont. bed motion */
    phist_data->cbm_out_sino = NULL;        /* Output sinogram for cont. bed motion */
    /* Pointers for actual histogramming arrays */
    phist_data->sino = NULL;        /* Integer histogram (sinograms) */
    phist_data->off_wind = NULL;    /* Integer "off window" sinogram for TX scatter */
    phist_data->fsino = NULL;       /* Float sinograms */
    phist_data->blank = NULL;       /* Float blank sinogram */
    phist_data->attn  = NULL;        /* Float attenuation correction */
    phist_data->scatter_profile = NULL;    /* Float TX scatter profile */
    phist_data->scatter = NULL;     /* Float scatter sinogram */
    /* Pointers for correction of delay/prompt ratios */
    phist_data->axial_prompt = NULL;                /* Axial prompt histogram */
    phist_data->axial_delay = NULL;                 /* Axial delay histogram */
    phist_data->axial_delay_prompt = NULL;          /* Axial delay/prompt ratio */
    /* Define the arrays for temperatures */
    phist_data->temperature_samples = NULL;         /* Number of temperature samples per sensor */
    phist_data->temperatures = NULL;                /* Temperature averages */
    /* Define the arrays for TX block singles processing */
    phist_data->tx_singles_samples = NULL;          /* Number of TX singles samples */
    phist_data->tx_singles = NULL;                  /* TX singles samples */
    
    return(SUCCESS);
}


/* free_hist_data

     Subroutine which "frees" the internal histogram data 
    structure, "phist_data", but not "phist_data" itself. This 
    allows the user to either "create" the histogram data 
    structure or have it as a "fixed" variable. 
 
*/

void free_hist_data(pHist_Data phist_data)
{
    
    /* Check that "phist_data" is "real" */
    if (phist_data == NULL) return;         /* Already freed? */
    /* Pointers for Z elements information */
    /*   NOTE that "z_elems" actually points to the "z_elements" in the PET "study" structure */
    if (phist_data->del_z != NULL) free((void *) phist_data->del_z);
    /* Pointers for crystal and block histograms - normalization stuff
       in particular, the component-based normalization */
    if (phist_data->crys_hist != NULL) free((void *) phist_data->crys_hist);
    if (phist_data->blk_hist != NULL) free((void *) phist_data->blk_hist);
    if (phist_data->blk_avg != NULL) free((void *) phist_data->blk_avg);
    if (phist_data->crys_inter != NULL) free((void *) phist_data->crys_inter);
    if (phist_data->crys_avg != NULL) free((void *) phist_data->crys_avg);
    if (phist_data->bucket_hist != NULL) free((void *) phist_data->bucket_hist);
    if (phist_data->geom_profile != NULL) free((void *) phist_data->geom_profile);
    /* Pointers for the "mean" counts for normalization */
    if (phist_data->avg_theta_cnt != NULL) free((void *) phist_data->avg_theta_cnt);
    if (phist_data->avg_Z_cnt != NULL) free((void *) phist_data->avg_Z_cnt);    
    if (phist_data->avg_seg_cnt != NULL) free((void *) phist_data->avg_seg_cnt); 
    /* Pointer for the "dwell time" for rotating src acquisitions */
    if (phist_data->dwell_time != NULL) free((void *) phist_data->dwell_time);
    if (phist_data->dwell_counts != NULL) free((void *) phist_data->dwell_counts);
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    if (phist_data->r_offset != NULL) free((void *) phist_data->r_offset);
    if (phist_data->theta_offset != NULL) free((void *) phist_data->theta_offset);
    if (phist_data->rt_offset != NULL) free((void *) phist_data->rt_offset);
    if (phist_data->sino_offset != NULL) free((void *) phist_data->sino_offset);
    /* Pointers for singles rates and number of samples */
    if (phist_data->ptsrc_corr != NULL) free((void *) phist_data->ptsrc_corr);
    if (phist_data->singles_samples != NULL) 
                    free((void *) phist_data->singles_samples);
    if (phist_data->singles != NULL) free((void *) phist_data->singles);
    if (phist_data->current_singles != NULL) free((void *) phist_data->current_singles);
    /* Pointers for "raw" singles rates and number of samples */
    if (phist_data->raw_singles_samples != NULL) 
                    free((void *) phist_data->raw_singles_samples);
    if (phist_data->raw_singles != NULL) free((void *) phist_data->raw_singles);
    if (phist_data->current_raw_singles != NULL) free((void *) phist_data->current_raw_singles);
    /* Values for deadtime samples and total DO NOT need to be "freed" */
    /* Pointer for delays for deadtime */
    if (phist_data->deadtime_delays != NULL) 
                    free((void *) phist_data->deadtime_delays);
    /* Pointer for continuous bed motion information */
          /* Start times for cont. bed motion planes */
    if (phist_data->cbm_plane_start != NULL) 
                    free((void *) phist_data->cbm_plane_start);
          /* Current plane offset in sinograms for cont. bed motion */
    if (phist_data->cbm_plane_offset != NULL) 
                    free((void *) phist_data->cbm_plane_offset);
          /* Number of LORs per plane */
    if (phist_data->cbm_plane_LORs != NULL) 
                    free((void *) phist_data->cbm_plane_LORs);
          /* Current total of LORs for each sampled plane */
    if (phist_data->cbm_total_LORs != NULL) 
                    free((void *) phist_data->cbm_total_LORs);
          /* Total number of steps for each sampled plane */
    if (phist_data->cbm_step_count != NULL) 
                    free((void *) phist_data->cbm_step_count);
          /* Planes that have been written to disk during CBM */
    if (phist_data->cbm_output_planes != NULL) 
                    free((void *) phist_data->cbm_output_planes);
          /* Input sinogram for cont. bed motion */
    if (phist_data->cbm_in_sino != NULL) 
                    free((void *) phist_data->cbm_in_sino);
          /* Output sinogram for cont. bed motion */
    if (phist_data->cbm_out_sino != NULL) 
                    free((void *) phist_data->cbm_out_sino);
    /* Pointers for actual histogramming arrays */
    if (phist_data->sino != NULL) free((void *) phist_data->sino);
    if (phist_data->off_wind != NULL) free((void *) phist_data->off_wind);
    if (phist_data->fsino != NULL) free((void *) phist_data->fsino);
    if (phist_data->blank != NULL) free((void *) phist_data->blank);
    if (phist_data->attn != NULL) free((void *) phist_data->attn);
    if (phist_data->scatter_profile != NULL) free((void *) phist_data->scatter_profile);
    if (phist_data->scatter != NULL) free((void *) phist_data->scatter);
    /* Pointers for correction of delay/prompt ratios */
    if (phist_data->axial_prompt != NULL) free((void *) phist_data->axial_prompt);
    if (phist_data->axial_delay != NULL) free((void *) phist_data->axial_delay);
    if (phist_data->axial_delay_prompt != NULL) free((void *) phist_data->axial_delay_prompt);
    /* Pointers for temperatures */
    if (phist_data->temperature_samples != NULL) free((void *) phist_data->temperature_samples);
    if (phist_data->temperatures != NULL) free((void *) phist_data->temperatures);
    /* Define the arrays for TX block singles processing */
    if (phist_data->tx_singles_samples != NULL) free((void *) phist_data->tx_singles_samples);
    if (phist_data->tx_singles != NULL) free((void *) phist_data->tx_singles);
    
}


/* create_hist_data

     Subroutine which "creates" the internal histogram data 
    structure, "phist_data", but not "phist_data" itself. This 
    allows the user to either "create" the histogram data 
    structure or have it as a "fixed" variable. 
 
*/
int create_hist_data(pHist_Data phist_data)
{
    int i, j, k, l, Errflg, itmp, itmpA, itmpB, cpr_d2, nprojs, nangs, sino_size;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, ax, ay, bx, by, cur_pr;
    int cur_Z, del_off, ssrb_pl, del_axis, cur_axis;
    int tot_crys, study_inter_cnt, optr[MAXTEMP];
    
    int num_sinos, tot_sinos, tot_sino_size;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, rtn_cnt;
    
    int *ltmp_ptr=NULL;
    
    int *cur_sino=NULL, *tmp_ptr=NULL;
    
    float rtmp, rtmpA;
    float otemp[MAXTEMP], ofrac[MAXTEMP], f1[MAXTEMP], f2[MAXTEMP];
    
    double theta0, theta, x0, x1, y0, y1, m_pt, b_pt;
    
    char ErrBuf[STRLEN];
    
    FILE *fptr;
    
    /* Check that "phist_data" is "real" */
    if (phist_data == NULL) return(FAILURE);    /* No structure? */
    
    /* First "inititalize" the histogram data structure */
    Errflg = init_hist_data(phist_data);
    if (Errflg != SUCCESS) return(Errflg);
    
    /* Clear error flag */
    Errflg = SUCCESS;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    if (_verbose) fprintf(stdout, "Total crystals: %d.\n", tot_crys); 
    
    /* Compute total number of LORs */
    itmp = 0;
    for (i = 0; i <= (_axial_crys - _max_rd - 1); i++) itmp += i;
    /* Get total # of "sinograms" with NO axial mashing */
    itmp = (_axial_crys * _axial_crys) - (2 * itmp);
    _total_LORs = itmp * sino_size;         /* Get total in sinogram */
    if (_verbose) {
      sprintf(ErrBuf, "Total number of unmashed sinograms: %d  total LORs: %d.", itmp, _total_LORs);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    }
    
    /* Z elements information created in "main" via "Calc_Z_Elements" */
    phist_data->z_elems = &_pStudy->z_elements[0];
    /* Add in the planes/axis */
    phist_data->del_z = (int *) malloc((unsigned int) _nAxes * sizeof(int));
    if (phist_data->del_z == NULL) {
      sprintf(ErrBuf, " Memory allocation error for del_z: %ul bytes.", 
              ((unsigned int) _nAxes * sizeof(int)));     
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);     
      return(FAILURE);     
    }
    /* Set number of "changing" elements - i.e. number of "axes" */
    phist_data->del_z[0] = 0;                         /* Set total offset */ 
    if (_nAxes > 1) {                      /* Add in the planes/axis */
      for (i = 1; i < _nAxes; i++) {
         /* Get current number of "planes" for this axis */
         if (_span != 1) {
           cur_Z = ((_max_Z - (((_span / 2) + 1) * 2)) - 
                    (2 * _span * (i - 1)));  
         } else {
           cur_Z = _max_Z - i;             /* Planes are just that */
         }
         cur_Z = phist_data->z_elems[i];
         /* "Past" total for offset */
         if (i == 1) {
           phist_data->del_z[i] = phist_data->del_z[i - 1] + (phist_data->z_elems[i - 1]);
         } else {
           phist_data->del_z[i] = phist_data->del_z[i - 1] + (2 * phist_data->z_elems[i - 1]);
         }
      }
    }
    
    
    /* Check for continuous bed motion and create appropriate arrays */
    if (_horiz_cbm_flg) {
      /* Start times for cont. bed motion planes */
      phist_data->cbm_plane_start = (int *) malloc((unsigned int) _tot_Z * sizeof(int));
      if (phist_data->cbm_plane_start == NULL) {
        sprintf(ErrBuf, " Memory allocation error for cbm_plane_start: %ul bytes.", 
                ((unsigned int) _tot_Z * sizeof(int)));     
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);     
        return(FAILURE);     
      }
      /* Current plane offset in sinograms for cont. bed motion */
      phist_data->cbm_plane_offset = (int *) malloc((unsigned int) _nAxes * sizeof(int));
      if (phist_data->cbm_plane_offset == NULL) {
        sprintf(ErrBuf, " Memory allocation error for cbm_plane_offset: %ul bytes.", 
                ((unsigned int) _nAxes * sizeof(int)));     
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);     
        return(FAILURE);     
      }
      /* Number of LORs per plane */
      phist_data->cbm_plane_LORs = (int *) malloc((unsigned int) _tot_Z * sizeof(int));
      if (phist_data->cbm_plane_LORs == NULL) {
        sprintf(ErrBuf, " Memory allocation error for cbm_plane_LORs: %ul bytes.", 
                ((unsigned int) _tot_Z * sizeof(int)));     
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);     
        return(FAILURE);     
      }
      /* Current total of LORs for each sampled plane */
      phist_data->cbm_total_LORs = (int *) malloc((unsigned int) _tot_Z * sizeof(int));
      if (phist_data->cbm_total_LORs == NULL) {
        sprintf(ErrBuf, " Memory allocation error for cbm_total_LORs: %ul bytes.", 
                ((unsigned int) _tot_Z * sizeof(int)));     
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);     
        return(FAILURE);     
      }
      /* Total number of steps for each sampled plane */
      phist_data->cbm_step_count = (int *) malloc((unsigned int) _tot_Z * sizeof(int));
      if (phist_data->cbm_step_count == NULL) {
        sprintf(ErrBuf, " Memory allocation error for cbm_step_count: %ul bytes.", 
                ((unsigned int) _tot_Z * sizeof(int)));     
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);     
        return(FAILURE);     
      }
      /* Planes that have been written to disk during CBM */
      phist_data->cbm_output_planes = (int *) malloc((unsigned int) (MAXAXES * MAX_CBM_PLANES) * 
                                                                     sizeof(int));
      if (phist_data->cbm_output_planes == NULL) {
        sprintf(ErrBuf, " Memory allocation error for cbm_output_planes: %ul bytes.", 
                ((unsigned int) (MAXAXES * MAX_CBM_PLANES) * sizeof(int)));     
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);     
        return(FAILURE);     
      }
      /* Input sinogram for cont. bed motion */
      phist_data->cbm_in_sino = (float *) malloc((unsigned int) sino_size * sizeof(float));
      if (phist_data->cbm_in_sino == NULL) {
        sprintf(ErrBuf, " Memory allocation error for cbm_in_sino: %ul bytes.", 
                ((unsigned int) sino_size * sizeof(float)));     
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);     
        return(FAILURE);     
      }
      /* Output sinogram for cont. bed motion */
      phist_data->cbm_out_sino = (float *) malloc((unsigned int) sino_size * sizeof(float));
      if (phist_data->cbm_out_sino == NULL) {
        sprintf(ErrBuf, " Memory allocation error for cbm_out_sino: %ul bytes.", 
                ((unsigned int) sino_size * sizeof(float)));     
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);     
        return(FAILURE);     
      }
      for (i = 0; i < _tot_Z; i++) {
        phist_data->cbm_plane_start[i] = -1;        /* "Clear" plane start times */
        phist_data->cbm_plane_LORs[i] = 0;          /* "Clear" number of LORs per plane */
        phist_data->cbm_total_LORs[i] = 0;          /* "Clear" total of LORs for each sampled plane */
        /* "Clear" number of steps for each sampled plane */
        phist_data->cbm_step_count[i] = 0;
      }
      for (i = 0; i < _nAxes; i++) {
        phist_data->cbm_plane_offset[i] = 0;        /* "Clear" plane offsets */
      }
      for (i = 0; i < (MAXAXES * MAX_CBM_PLANES); i++) {
        phist_data->cbm_output_planes[i] = 0;       /* "Clear" output planes */
      }
    }
    
    /* Initialize our pointer arrays used to specify the sinograms */
    /* Do the BIG one first - the sinogram array */
    tot_sino_size = _tot_Z * sino_size;
    /* Setup offset for delays, if needed */
    switch (_delays_usage) {
      case NO_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* No offset for delay sino volume */
        break;
      case SUBTRACT_DELAYS:
      case SUBTRACT_GENERATED_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* Offset to "trues" (p-d) sino vol */
        break;
      case SEPARATE_DELAYS:
      case SEPARATE_GENERATED_DELAYS:
      default:
        num_sinos = 2;                  /* "2" sino volumes */
        delay_offset = tot_sino_size;   /* Offset to delays sino volume */
        break;
    }
    /* Always do prompts and delays separate, regardless of "delays_usage" */
    if ((_output_mode != NormData) && !_limited_memory) {
      num_sinos = 2;                    /* "2" sino volumes */
      delay_offset = tot_sino_size;     /* Offset to delays sino volume */
    }
    /* If singles, ONLY "prompts" are needed */
    if (_acq_mode == ACQ_SINGLES) {
      num_sinos = 1;                  /* Only "1" sino volume */
      delay_offset = 0;               /* No offset for delay sino volume */
    }
    
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //tot_sinos = _gating_bins * num_sinos;     /* Get "total" sinos in ALL gates */
    tot_sinos = num_sinos;     /* Get "total" sinos in SINGLE gates */
    
    /* Create actual histogramming array */
    if (_TX_sino_in) {
      phist_data->sino = (int *) malloc((unsigned int) sino_size * sizeof(int));
      if (phist_data->sino == NULL) {
        sprintf(ErrBuf, " Memory allocation error for sinograms: %ul bytes.", 
                ((unsigned int) sino_size * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
    } else {
      phist_data->sino = (int *) malloc((unsigned int) tot_sinos * tot_sino_size * sizeof(int));
      if (phist_data->sino == NULL) {
        sprintf(ErrBuf, " Memory allocation error for sinograms: %ul bytes.", 
                ((unsigned int) tot_sinos * tot_sino_size * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
        phist_data->off_wind = (int *) malloc((unsigned int) tot_sinos * tot_sino_size * 
                                                              sizeof(int));
        if (phist_data->off_wind == NULL) {
          sprintf(ErrBuf, " Memory allocation error for off-window sinograms: %ul bytes.", 
                  ((unsigned int) tot_sinos * tot_sino_size * sizeof(int)));
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);     
        }
      }
    }
    
    // DFN 11/05/03 Added support for geometric normalization of cont. bed motion
    if ((_output_mode == SinoData) && _horiz_cbm_flg && _cbm_geo_norm) {
      /* Create a float sinogram for normalization purposes */
      phist_data->fsino = (float *) malloc((unsigned int) sino_size * sizeof(float));
      if (phist_data->fsino == NULL) {
        sprintf(ErrBuf, " Memory allocation error for float sinogram: %ul bytes.", 
                ((unsigned int) sino_size * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
    }
    
    /* Allocate a "block" or crystal interference histogram array (spare) */
    phist_data->blk_hist = (int *) malloc((unsigned int) tot_crys * sizeof(int));
    if (phist_data->blk_hist == NULL) {
      sprintf(ErrBuf, " Memory allocation error for blk_hist: %ul bytes.", 
              ((unsigned int) tot_crys * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear array */
    izero(phist_data->blk_hist, tot_crys);
    
    if (_output_mode == NormData) {
      /* Create the float sinogram for normalization */
      phist_data->fsino = (float *) malloc((unsigned int) tot_sinos * 
                                               tot_sino_size * sizeof(float));
      if (phist_data->fsino == NULL) {
        sprintf(ErrBuf, " Memory allocation error for sinograms: %ul bytes.", 
                ((unsigned int) tot_sinos * tot_sino_size * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
    
      /* Create the crystal interference arrays */
      if (nprojs < _def_projs) study_inter_cnt = _def_projs * _trans_crys_per_blk;
      else study_inter_cnt = nprojs * _trans_crys_per_blk;
      phist_data->crys_inter = (float *) malloc((unsigned int) study_inter_cnt * sizeof(float));
      if (phist_data->crys_inter == NULL) {
        sprintf(ErrBuf, " Memory allocation error for crys_inter: %ul bytes.", 
                ((unsigned int) study_inter_cnt * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      /* Fill interference histograms with 0's */
      for (i = 0; i < study_inter_cnt; i++) {
        phist_data->crys_inter[i] = 0.0;
      }
      
      /* Check for "max" # of projections */
      if (nprojs < _def_projs) itmp = _def_projs;
      else itmp = nprojs;
      /* Create the array for crystal average */
      phist_data->blk_avg = (int *) malloc((unsigned int) itmp * sizeof(int));
      if (phist_data->blk_avg == NULL) {
        sprintf(ErrBuf, " Memory allocation error for blk_avg: %ul bytes.", 
                ((unsigned int) itmp * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      
      /* Create the array for crystal average */
      phist_data->crys_avg = (float *) malloc((unsigned int) itmp * sizeof(float));
      if (phist_data->crys_avg == NULL) {
        sprintf(ErrBuf, " Memory allocation error for crys_avg: %ul bytes.", 
                ((unsigned int) itmp * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      } 
      /* Fill average with 0's */
      for (i = 0; i < itmp; i++) {
        phist_data->blk_avg[i] = 0;
        phist_data->crys_avg[i] = 0.0;
      }
      
      /* Create the arrays for the "mean" counts for normalization */
      /* "Average" counts in each theta */
      phist_data->avg_theta_cnt = (float *) malloc((unsigned int) 
                                                    nangs * sizeof(float));
      if (phist_data->avg_theta_cnt == NULL) {
        sprintf(ErrBuf, " Memory allocation error for mean theta counts: %ul bytes.", 
                ((unsigned int) nangs * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE); 
      } 
      /* Fill average with 0's */
      for (i = 0; i < nangs; i++) {
        phist_data->avg_theta_cnt[i] = 0.0;
      }
      /* "Average" counts in each plane */
      phist_data->avg_Z_cnt = (float *) malloc((unsigned int) 
                                                    _max_Z * sizeof(float));
      if (phist_data->avg_Z_cnt == NULL) {
        sprintf(ErrBuf, " Memory allocation error for mean plane counts: %ul bytes.", 
                ((unsigned int) _max_Z * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      } 
      /* Fill average with 0's */
      for (i = 0; i < _max_Z; i++) {
        phist_data->avg_Z_cnt[i] = 0.0;
      }
      /* "Average" counts in each segment */
      itmp = (2 * _nAxes) - 1;
      phist_data->avg_seg_cnt = (float *) malloc((unsigned int) 
                                                    itmp * sizeof(float));
      if (phist_data->avg_seg_cnt == NULL) {
        sprintf(ErrBuf, " Memory allocation error for mean segment counts: %ul bytes.", 
                ((unsigned int) itmp * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      } 
      /* Fill average with 0's */
      for (i = 0; i < itmp; i++) {
        phist_data->avg_seg_cnt[i] = 0.0;
      }
    }
    
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    /* Allocate transaxial pointer offset arrays */
    itmp = 2;
    crys_shft = 1;
    while (itmp < _crys_per_ring)  {
      itmp *= 2;      /* Get pwr of 2 crystal number */
      crys_shft++;     /*   and get number of shifts */
    }
    
    phist_data->r_offset = (int *) malloc((unsigned int) itmp * itmp * sizeof(int));
    if (phist_data->r_offset == NULL) {
      sprintf(ErrBuf, " Memory allocation error for r_offset: %ul bytes.", 
              ((unsigned int) itmp * itmp * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    phist_data->theta_offset = (int *) malloc((unsigned int) itmp * itmp * sizeof(int));
    if (phist_data->theta_offset == NULL) {
      sprintf(ErrBuf, " Memory allocation error for theta_offset: %ul bytes.", 
              ((unsigned int) itmp * itmp * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    phist_data->rt_offset = (int *) malloc((unsigned int) itmp * itmp * sizeof(int));
    if (phist_data->rt_offset == NULL) {
      sprintf(ErrBuf, " Memory allocation error for rt_offset: %ul bytes.", 
              ((unsigned int) itmp * itmp * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    crys_pwr2 = itmp;                        /* Save the "offset" */
    crys_pwr2_sq = crys_pwr2 * crys_pwr2;    /* Get the square */
    
    /* Allocate axial pointer offset arrays */
    itmp = 2;
    axial_shft = 1;
    /* while (itmp < (_axial_crys * _axial_crys)) { */
    while (itmp < _axial_crys) { 
      itmp *= 2;         /* Get pwr of 2 crystal number */
      axial_shft++;       /*   and get the "shift" */
    }
    
    phist_data->sino_offset = (int *) malloc((unsigned int) itmp * itmp * sizeof(int));
    if (phist_data->sino_offset == NULL) {
      sprintf(ErrBuf, " Memory allocation error for sino_offset: %ul bytes.", 
              ((unsigned int) itmp * itmp * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    axial_pwr2 = itmp;                   /* Save the "offset" */
    axial_pwr2_sq = axial_pwr2 * axial_pwr2;     /* Get the square */
    
    /* Fill in the transaxial offset arrays with "not valid" */
    //for (ax = 0; ax < _crys_per_ring; ax++) {
    //  for (bx = 0; bx < _crys_per_ring; bx++) {
    //    itmp = (ax << crys_shft) + bx;
    //    /* Set offsets to invalid values */
    //    phist_data->r_offset[itmp] = -1;
    //    phist_data->theta_offset[itmp] = 0;
    //    phist_data->rt_offset[itmp] = -1;
    //  }
    //}
    
    /* Fill in the transaxial offset arrays with "not valid" */
    for (ax = 0; ax < crys_pwr2; ax++) {
      for (bx = 0; bx < crys_pwr2; bx++) {
        itmp = (ax * crys_pwr2) + bx;
        /* Set offsets to invalid values */
        phist_data->r_offset[itmp] = -1;
        phist_data->theta_offset[itmp] = 0;
        phist_data->rt_offset[itmp] = -1;
      }
    }
    
    /* Check for fan beam output */
    if (_fan_beam) {
      /* Fill in the transaxial offset arrays with "crystal" values */
      for (ax = 0; ax < _crys_per_ring; ax++) {
        for (bx = 0; bx < _crys_per_ring; bx++) {
          /* First one direction */
          itmp = (ax << crys_shft) + bx;
          /* Store sino offset */
          phist_data->rt_offset[itmp] = (ax * _crys_per_ring) + bx;
          phist_data->theta_offset[itmp] = 1;           /* Set "ax" direction to + */
          /* Then the other direction */
          //itmp = (bx << crys_shft) + ax;
          //phist_data->rt_offset[itmp] = (ax * _crys_per_ring) + bx;
          //phist_data->theta_offset[itmp] = -1;          /* Set "bx" direction to - */
        }
      }
    } else {
      /* Fill in the transaxial offset arrays with "correct" values */
      by = ((_crys_per_ring * 3) / 4) - 1;    /* Get starting crystals */
      /* "Fix" the intrinsic rotation due to block positioning */
      by += _intrinsic_crystal_offset;
      if (by >= _crys_per_ring) by -= _crys_per_ring;     /* Make sure... */
      if (by < 0) by += _crys_per_ring;                   /*   or the "other" way */
      ay = by + 1;
      /* Correct for Focus being a crystal at top-dead-center */
      //if (_model == FOCUS_220) {
      //  by -= 1;    /* Get starting crystal */
      //}
      for (i = 0; i < nangs; i++) {
        ax = ay;                              /* Get starting crystals */
        bx = by;
        /* fprintf(stdout, "Angle: %d  ax: %d  bx:%d\n", i, ax, bx); */
        for (j = 0; j < _crys_per_ring - 1; j++) {
          if (ax >= _crys_per_ring) ax -= _crys_per_ring; /* Get "correct" crystal */
          if (ax < 0) ax += _crys_per_ring;               /* Get "correct" crystal */
          if (bx >= _crys_per_ring) bx -= _crys_per_ring; /* Get "correct" crystal */
          if (bx < 0) bx += _crys_per_ring;               /* Get "correct" crystal */
        
          /* fprintf(stdout, "Angle: %d  j: %d  ax: %d  bx:%d\n", i, j, ax, bx); */
          /* Changed to use the "current projection" for testing... */
          /* Correct for a crystal at top-dead-center */
          cur_pr = j - del_trim + 1;
          
          /* Do ONLY the selected range of projection elements */
          //if ((j >= 0) && (j < nprojs)) {
          if ((cur_pr >= 0) && (cur_pr < nprojs)) {
          //if ((j >= (del_trim - 1)) && (j < (_crys_per_ring - del_trim - 1))) {
          //  cur_pr = j - del_trim + 1;
            /*
            fprintf(stdout, " Angle: %d  proj: %d  ax: %d  bx: %d.\n", 
                            i, cur_pr, ax, bx);
            */
            //if (((i == 0) || (i == (nangs / 2))) && 
            //    ((cur_pr > ((nprojs / 2) - 4)) && (cur_pr < ((nprojs / 2) + 4)))) 
            //    fprintf(stdout, " %d  %d  %d  %d\n", i, cur_pr, ax, bx);
            /* First one direction */
            itmp = (ax << crys_shft) + bx;
            /* Store sino offset */
            phist_data->rt_offset[itmp] = (i * nprojs) + cur_pr;
            phist_data->theta_offset[itmp] = 1;           /* Set "ax" direction to + */
            /* Then the other direction */
            itmp = (bx << crys_shft) + ax;
            phist_data->rt_offset[itmp] = (i * nprojs) + cur_pr;
            phist_data->theta_offset[itmp] = -1;          /* Set "bx" direction to - */
          }
          /* Correct for a crystal at top-dead-center */
          if (((j / 2) * 2) == j) {
            ax++;
          } else {
            bx--;
          }
        
        }
        /* Increment crystal values for next angle */
        ay++;
        by++;
      }
    }
    
    /* Fill in the axial offset arrays with "not valid" */
    for (ay = 0; ay < axial_pwr2; ay++) {
      for (by = 0; by < axial_pwr2; by++) {
        itmp = (ay * axial_pwr2) + by;
        /* Set offsets to invalid values */
        phist_data->sino_offset[itmp] = -1;
      }
    }
    
    /* Fill in the axial offset arrays */
    for (ay = 0; ay < _axial_crys; ay++) {
      for (by = 0; by < _axial_crys; by++) {
        itmp = (ay << axial_shft) + by;
        //phist_data->sino_offset[itmp] = -1;          /* Set offset to invalid value */
        ssrb_pl = ay + by;               /* Get SSRB plane value */
        if (_bin_type == SSRB) {
          if (_span == 1) ssrb_pl /= 2;     /* Check for directs only */
          del_off = ay - by;             /* Get ring diff */
          if (del_off < 0) del_off *= -1;    /* Absolutely */ 
          if (del_off <= _max_rd) {
            /* Set sinogram offset (plane) */
            if (_horiz_cbm_flg) {
              phist_data->sino_offset[itmp] = 0;
              /* Increment number of LORs per plane */
              phist_data->cbm_plane_LORs[ssrb_pl]++;
            } else phist_data->sino_offset[itmp] = ssrb_pl;
            //phist_data->sino_offset[itmp] *= sino_size;  /*  include sino size */ 
          }
        } else if (_span != 1) {
          del_axis = (ay - by);          /* Get "delta" axis */
          if (del_axis < 0) {
            del_axis -= span2; 
          } else del_axis += span2;
          del_axis /= _span;
          cur_axis = del_axis;                   /* Save it as "current" axis */
          if (del_axis < 0) del_axis *= -1;      /*   but use "absolute" */
          if (del_axis < _nAxes) {
            /* Get plane offset in axis */
            del_off = ssrb_pl - ((_max_Z - phist_data->z_elems[del_axis]) / 2);
            if (cur_axis < 0) {
              /* Set sinogram offset for negative axis */
              if (_horiz_cbm_flg) {
                phist_data->sino_offset[itmp] = phist_data->del_z[del_axis] + 
                                                phist_data->z_elems[del_axis];
                /* Increment number of LORs per plane */
                phist_data->cbm_plane_LORs[phist_data->sino_offset[itmp] + del_off]++;
              } else phist_data->sino_offset[itmp] = del_off + phist_data->del_z[del_axis] + 
                                                        phist_data->z_elems[del_axis];
            } else {
              /* Set sinogram offset */
              if (_horiz_cbm_flg) {
                phist_data->sino_offset[itmp] = phist_data->del_z[del_axis];
                /* Increment number of LORs per plane */
                phist_data->cbm_plane_LORs[phist_data->sino_offset[itmp] + del_off]++;
              } else phist_data->sino_offset[itmp] = del_off + phist_data->del_z[del_axis];
            }
            //phist_data->sino_offset[itmp] *= sino_size;  /*  include sino size */ 
          }
        } else {
          del_axis = (ay - by);          /* Get "delta" axis */
          cur_axis = del_axis;                   /* Save it as "current" axis */
          if (del_axis < 0) del_axis *= -1;      /*   but use "absolute" */
          if (del_axis < _nAxes) {
            /* Get plane offset in axis */
            del_off = (ssrb_pl - del_axis) / 2;
            if (cur_axis < 0) {
              /* Set sinogram offset for negative axis */
              if (_horiz_cbm_flg) {
                phist_data->sino_offset[itmp] = phist_data->del_z[del_axis] + 
                                                phist_data->z_elems[del_axis];
                /* Increment number of LORs per plane */
                phist_data->cbm_plane_LORs[phist_data->sino_offset[itmp] + del_off]++;
              } else phist_data->sino_offset[itmp] = del_off + phist_data->del_z[del_axis] + 
                                                        phist_data->z_elems[del_axis];
            } else {
              /* Set sinogram offset */
              if (_horiz_cbm_flg) {
                phist_data->sino_offset[itmp] = phist_data->del_z[del_axis];
                /* Increment number of LORs per plane */
                phist_data->cbm_plane_LORs[phist_data->sino_offset[itmp] + del_off]++;
              } else phist_data->sino_offset[itmp] = del_off + phist_data->del_z[del_axis];
            }
            //phist_data->sino_offset[itmp] *= sino_size;  /*  include sino size */ 
          } 
        }
      }
    }
   
    /* Allocate the crystal efficiency histogram array */
    phist_data->crys_hist = (int *) malloc((unsigned int) num_sinos * tot_crys * 
                                sizeof(int));
    if (phist_data->crys_hist == NULL) {
      sprintf(ErrBuf, " Memory allocation error for crys_hist: %ul bytes.", 
              ((unsigned int) num_sinos * tot_crys * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
   
    /* Zero the crystal histogram array */
    ltmp_ptr = phist_data->crys_hist;
    for (i = 0; i < (num_sinos * _axial_crys); i++) {
      for (j = 0; j < _crys_per_ring; j++) {
        *ltmp_ptr++ = 0;                  /* Clear it */
      }
    }
    
    /* If acquiring with point source in "singles" mode, 
       use the "bucket" histograms */
    if (_acq_mode == ACQ_SINGLES) {
   
      /* Allocate the crystal efficiency histogram array for TX verify */
      phist_data->bucket_hist = (int *) malloc((unsigned int) tot_crys * 
                                  _num_trans_modules * 
                                  sizeof(int));
      if (phist_data->bucket_hist == NULL) {
        sprintf(ErrBuf, " Memory allocation error for bucket_hist: %ul bytes.", 
                ((unsigned int) tot_crys * _num_trans_modules * 
                                 sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
   
      /* Zero the crystal histogram array for TX verify */
      ltmp_ptr = phist_data->bucket_hist;
      for (i = 0; i < _num_trans_modules; i++) {
        for (j = 0; j < tot_crys; j++) {
          *ltmp_ptr++ = 0;                  /* Clear it */
        }
      }
      
      /* Create the TX block singles arrays */
      itmp = _num_trans_blks * _num_axial_blks * _crys_per_ring * _axial_crys;
      phist_data->tx_singles_samples = (int *) malloc((unsigned int) itmp * sizeof(int));
      if (phist_data->tx_singles_samples == NULL) {
        sprintf(ErrBuf, " Memory allocation error for tx_singles_samples: %ul bytes.", 
                ((unsigned int) itmp * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      phist_data->tx_singles = (float *) malloc((unsigned int) itmp * sizeof(float));
      if (phist_data->tx_singles == NULL) {
        sprintf(ErrBuf, " Memory allocation error for tx_singles: %ul bytes.", 
                ((unsigned int) itmp * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      /* Clear the TX block singles arrays */
      for (i = 0; i < itmp; i++) {
        phist_data->tx_singles_samples[i] = 0;
        phist_data->tx_singles[i] = 0.0F;
      }
    }
    
    /* Allocate the geometric profile histogram array */
    phist_data->geom_profile = (int *) malloc((unsigned int) num_sinos * nprojs * 
                                                sizeof(int));
    if (phist_data->geom_profile == NULL) {
      sprintf(ErrBuf, " Memory allocation error for geom_profile: %ul bytes.", 
              ((unsigned int) num_sinos * nprojs * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
   
    /* Zero the geometric profile histogram array */
    ltmp_ptr = phist_data->geom_profile;
    for (i = 0; i < (num_sinos * nprojs); i++) {
      *ltmp_ptr++ = 0;                  /* Clear it */
    }
    
    /* Setup the axial prompt/delay histograms */
    phist_data->axial_prompt = (float *) malloc((unsigned int) axial_pwr2_sq * sizeof(float));
    if (phist_data->axial_prompt == NULL) {
      sprintf(ErrBuf, " Memory allocation error for axial prompt histogram: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    phist_data->axial_delay = (float *) malloc((unsigned int) axial_pwr2_sq * sizeof(float));
    if (phist_data->axial_delay == NULL) {
      sprintf(ErrBuf, " Memory allocation error for axial delay histogram: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    phist_data->axial_delay_prompt = (float *) malloc((unsigned int) axial_pwr2_sq * sizeof(float));
    if (phist_data->axial_delay_prompt == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float axial delay_prompt ratio: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear axial ring histograms */
    for (i = 0; i < axial_pwr2_sq; i++) {
      phist_data->axial_prompt[i] = 0.0F;
      phist_data->axial_delay[i] = 0.0F;
      phist_data->axial_delay_prompt[i] = 0.0F;
    } 
    
    /* Setup the array for the "dwell time" for rotating src acquisitions */
    if (_acq_mode != ACQ_COIN) {
      phist_data->dwell_time = (int *) malloc((unsigned int) tot_crys * sizeof(int));
      if (phist_data->dwell_time == NULL) {
        sprintf(ErrBuf, " Memory allocation error for dwell_time: %ul bytes.", 
                ((unsigned int) tot_crys * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      phist_data->dwell_counts = (int *) malloc((unsigned int) tot_crys * sizeof(int));
      if (phist_data->dwell_counts == NULL) {
        sprintf(ErrBuf, " Memory allocation error for dwell_counts: %ul bytes.", 
                ((unsigned int) tot_crys * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
   
      /* Set the dwell time histogram arrays */
      for (i = 0; i < tot_crys; i++) {
        phist_data->dwell_time[i] = 1;      /* Set "dwell" and counts to "1", i.e. same for all */
        phist_data->dwell_counts[i] = 1;
      }
    }
    
    
    /* If needed, allocate the pt src Z calibration array */
    if (_debug & DEBUG_PTSRC_CALIB) {
      _pt_src_Z_calib = (int *) malloc((unsigned int) _max_Z * _axial_crys * 
                                                  sizeof(int));
      if (_pt_src_Z_calib == NULL) {
        sprintf(ErrBuf, " Memory allocation error for _pt_src_Z_calib: %ul bytes.", 
                ((unsigned int) _max_Z * _axial_crys * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
   
      /* Zero the pt src Z calibration array */
      ltmp_ptr = _pt_src_Z_calib;
      for (i = 0; i < (_max_Z * _axial_crys); i++) {
        *ltmp_ptr++ = 0;                  /* Clear it */
      }
    }
    
    /* If acquiring with point source, adjust LOR of point radius */
    if ((_acq_mode == ACQ_SINGLES) || (_acq_mode == ACQ_WINTXCOIN)) {
      
      itmp = _steps_per_rev * _steps_per_rev;     /* Base it on pt src position */
      itmp *= (_encoder_mult * _encoder_mult);
      phist_data->ptsrc_corr = (int *) malloc((unsigned int) (itmp * sizeof(int)));
      if (phist_data->ptsrc_corr == NULL) {
        sprintf(ErrBuf, " Memory allocation error for ptsrc_corr: %ul bytes.", 
                (unsigned int) (itmp * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      /* Initialize mask */
      for (i = 0; i < nangs; i++) {
        for (j = 0; j < nprojs; j++) _block_mask[(i * nprojs) + j] = 1.0F;
      }
      if (_ptsrc_corr_type) {       /* Either correct it or not */
        /* Get offset based on default projections */
        itmp = (nprojs - _pModel->default_projections) / 2;
        /* Initialize mask for "turned off blocks" */
        if (_model == RODENT) {
          /* Get number of points */
          itmpB = itmp + 11;
          for (i = (itmpB / 2); i < itmpB; i++) {
            itmpA = i / 2;
            for (j = -itmpA; j < itmpA + 1; j++) {
              k = (itmp + 10 - i);
              if ((k >= 0) && (k < nprojs)) {
                l = (11 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (44 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (77 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
              }
              k = (itmp + 73 + i);
              if ((k >= 0) && (k < nprojs)) {
                l = (11 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (44 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (77 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
              }
            }
          }
        } else if (_model == PRIMATE) {
          /* Get number of points */
          itmpB = itmp + 40;
          for (i = (itmpB / 2); i < itmpB; i++) {
            itmpA = i / 2;
            for (j = -itmpA; j < itmpA + 1; j++) {
              k = (itmp + 39 - i);
              if ((k >= 0) && (k < nprojs)) {
                l = (24 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (80 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (136 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
              }
              k = (itmp + 152 + i);
              if ((k >= 0) && (k < nprojs)) {
                l = (24 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (80 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (136 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
              }
            }
          }
        } else if (_model == FOCUS_220) {
          /* Get number of points */
          itmpB = itmp + 60;
          for (i = (itmpB / 2); i < itmpB; i++) {
            itmpA = i / 2;
            for (j = -itmpA; j < itmpA + 1; j++) {
              k = (itmp + 59 - i);
              if ((k >= 0) && (k < nprojs)) {
                l = (36 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (120 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (204 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
              }
              k = (itmp + 228 + i);
              if ((k >= 0) && (k < nprojs)) {
                l = (36 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (120 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
                l = (204 + j);
                if ((l >= 0) && (l < nangs)) {
                  l *= nprojs;
                  _block_mask[l + k] = 0.0F;
                }
              }
            }
          }
        }
        // DFN 09/23/04  Reset the block mask - make it "straight"
        if (FALSE) {
          itmp = (((_pModel->default_projections - 
                   ((_crys_per_ring / (2 * _pModel->virtual_transaxial_modules)) * 4)) * 2) / 5);
          itmp += ((nprojs - _pModel->default_projections) / 2);
          /* Check for "out-of-range" during processing */
          for (i = 0; i < nangs; i++) {
            itmpA = i * nprojs;
            for (j = 0; j < nprojs; j++) {
              _block_mask[itmpA + j] = 1.0F;
              if ((itmp > 0) && ((j < itmp) || (j >= (nprojs - itmp)))) _block_mask[itmpA + j] = 0.0F;
            }
          }
        }
        /* Check for debug output */
        if (_debug & DEBUG_BLOCK_MASK) {
          /* Open the file by just doing a write with "w+b" */
          fptr = fopen("mask.corr", "wb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening singles mask file - mask.corr.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE); 
          }
          rtn_cnt = fwrite((char *) _block_mask, sizeof(float), sino_size, fptr);
          if (rtn_cnt != sino_size) {                   /* A "real" problem now */ 
            sprintf(ErrBuf, "Error writing singles file - mask.corr.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf); 
            fprintf(stderr, "%s\n", ErrBuf);
            fclose(fptr);
            return(FAILURE); 
          }
          fclose(fptr);
        }
        /* Define invalid crystal positions */
        for (i = 0; i < _steps_per_rev_mult; i++) {
          phist_data->ptsrc_corr[i] = -1;
        }
        /* Check for output of pt src correction into file */
        if (_debug & DEBUG_INPUT_PTSRC_CORR) {
          /* Open the file by just doing a read with "rb" */
          fptr = fopen("ptsrc.corr", "rb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening input pt src corr file - ptsrc.corr.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            if (phist_data->ptsrc_corr != NULL) free((void *) phist_data->ptsrc_corr);
            return(FAILURE); 
          }
          /* Get actual byte count to read */
          itmp = _steps_per_rev_mult * sizeof(int);
          /* Read the data, just a single "row" */
          itmpA = fread((char *) phist_data->ptsrc_corr, 1, itmp, fptr);
          if (itmpA == 0) {                      /* Check for errors */
              return(FAILURE);
          }
          /* Close the file, since we're done */
          fclose(fptr);  
        } else {
          /* Calculate all positions from point source at 0 */
          /* Do all opposing positions (use symmetry) */
          for (i = 0; i < (_steps_per_rev_mult / 2); i++) { 
            /* Get detector angle */
            theta0 = (((float) i + 0.5) * ((float) _crys_per_ring / (float) _steps_per_rev_mult) * 
                                          _trans_pitch) / _radius; 
            theta0 = ((float) i / (float) _steps_per_rev_mult) * _PI2X;
            /* Get "starting" x and y positions of "correct" LOR */
            x0 = _radius * cos(theta0);
            y0 = _radius * sin(theta0);
            /* Check for "vertical" LOR */
            if (x0 == _ptsrc_radius) {
              itmp = (_steps_per_rev_mult - i) % _steps_per_rev_mult;
            } else {
              /* Calculate slope and y-intercept of "correct" LOR */
              m_pt = y0 / (x0 - _ptsrc_radius);
              b_pt = y0 - (x0 * m_pt);
              /* With these, calculate "other" end of LOR */
              x1 = -(((m_pt * ((2.0 * y0) - (m_pt * x0))) + x0) / 
                     ((m_pt * m_pt) + 1.0));
              y1 = (m_pt * x1) + b_pt;
              /* Calculate angle and delta from "0" in  */
              theta = acos(x1 / _radius);
              /* Distance between 0 and "correct" detector (in "detectors") */
              rtmp = (_radius * (float) theta) / 
                     (((float) _crys_per_ring / (float) _steps_per_rev_mult) * _trans_pitch);
              rtmp = (((float) theta / (float) _PI2X) * (float) _steps_per_rev_mult) + 0.5F;
              itmpA = (int) rtmp;         /* Now it's in "detector" steps */
              if (y1 >= 0.0F) {
                itmp = itmpA % _steps_per_rev_mult;
                itmp = itmpA; 
              } else {
                itmp = (_steps_per_rev_mult - itmpA) % _steps_per_rev_mult;
                itmp = (_steps_per_rev_mult - itmpA); 
              }
            }
            /* Store values away */
            phist_data->ptsrc_corr[i] = itmp;
            phist_data->ptsrc_corr[_steps_per_rev_mult - i - 1] = (_steps_per_rev_mult - itmp) % 
                                              _steps_per_rev_mult;
            phist_data->ptsrc_corr[_steps_per_rev_mult - i - 1] = (_steps_per_rev_mult - itmp) + 
                                                              _steps_per_rev_mult;
        
            /*
            fprintf(stdout, "theta0: %f  theta: %f  itmpA: %d  itmp: %d\n", 
                             theta0, theta, itmpA, itmp);
            fprintf(stdout, "  x0: %f  y0: %f  m_pt: %f  b_pt: %f  x1: %f  y1: %f\n", 
                             x0, y0, m_pt, b_pt, x1, y1);
            */
          }
        }
        /* Now setup the "correct" values for the other detectors */
        for (i = 1; i < _steps_per_rev_mult; i++) {
          for (j = 1; j < _steps_per_rev_mult; j++) {
            itmp = phist_data->ptsrc_corr[((i - 1) * _steps_per_rev_mult) + (j - 1)];
            if (itmp != -1) {
              itmp++;                             /* Incr previous value */
              //itmp = (itmp % _steps_per_rev_mult);     /*   and "mod" it */
              phist_data->ptsrc_corr[(i * _steps_per_rev_mult) + j] = itmp;
            } else {
              phist_data->ptsrc_corr[(i * _steps_per_rev_mult) + j] = -1;
            }
          }
          /* Take care of the "last" detector for this detector */
          itmp = phist_data->ptsrc_corr[(i * _steps_per_rev_mult) - 1];    /* "just" before it */
          if (itmp != -1) {
            itmp++;                             /* Incr previous value */
            //itmp = (itmp % _steps_per_rev_mult);     /*   and "mod" it */
            if (itmp > phist_data->ptsrc_corr[(i * _steps_per_rev_mult) + 1]) itmp -= _steps_per_rev_mult;
            phist_data->ptsrc_corr[(i * _steps_per_rev_mult)] = itmp;
          } else {
            phist_data->ptsrc_corr[(i * _steps_per_rev_mult)] = -1;
          }
        }
        /* Now setup the pt src correction to point to a detector */
        rtmpA = (float) _crys_per_ring / (float) _steps_per_rev_mult;
        for (i = 0; i < _steps_per_rev_mult; i++) {
          rtmp = (float) i * rtmpA;
          optr[i] = (int) rtmp;
          f1[i] = rtmp - (float) optr[i];
          f2[i] = 1.0F - f1[i];
        }
        for (i = 0; i < _steps_per_rev_mult; i++) {
          for (j = 0; j < _crys_per_ring; j++) {
            otemp[j] = 0.0F;
            ofrac[j] = 0.0F;
          }
          itmp = i * _steps_per_rev_mult;
          for (j = 0; j < _steps_per_rev_mult; j++) {
            otemp[optr[j]] += ((float) phist_data->ptsrc_corr[itmp + j] * f2[j]);
            ofrac[optr[j]] += f2[j];
            if (optr[j] >= (_crys_per_ring - 1)) {
              otemp[0] += ((float) (phist_data->ptsrc_corr[itmp + j] - _steps_per_rev_mult) * f1[j]);
              ofrac[0] += f1[j];
            } else {
              otemp[optr[j] + 1] += ((float) phist_data->ptsrc_corr[itmp + j] * f1[j]);
              ofrac[optr[j] + 1] += f1[j];
            }
          }
          for (j = 0; j < _crys_per_ring; j++) {
            rtmp = (otemp[j] / ofrac[j]) * rtmpA;
            if (rtmp >= 0.0F) {
              phist_data->ptsrc_corr[itmp + j] = (int) rtmp % _crys_per_ring;
            } else {
              phist_data->ptsrc_corr[itmp + j] = -1;
            }
          }
        }
      } else {                  /* This is for NO correction */
        /* Set the pt src correction array to "point" to the current "ax" */
        for (i = 0; i < _crys_per_ring; i++) {
          itmp = i;
          for (j = 0; j < _crys_per_ring; j++) {
            phist_data->ptsrc_corr[(i * _crys_per_ring) + j] = itmp;
          }
        }
      }
      /* Check for output of pt src correction into file */
      if (_debug & DEBUG_PTSRC_CORR) {
        /* Open the file by just doing a write with "w+b" */
        fptr = fopen("ptsrc.corr", "wb");     /* Open the file */
        if (fptr == NULL) {                   /* A "real" problem now */
          sprintf(ErrBuf, "Error opening pt src corr file - ptsrc.corr.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          if (phist_data->ptsrc_corr != NULL) free((void *) phist_data->ptsrc_corr);
          return(FAILURE); 
        }
        /* Output each crystal "correction" */
        if (_ptsrc_corr_type) {
          itmp = _crys_per_ring;   /* Get size of array */
          //itmp = _steps_per_rev_mult;   /* Get size of array */
          tmp_ptr = phist_data->ptsrc_corr;
          for (i = 0; i < _steps_per_rev_mult; i++) {
            rtn_cnt = fwrite(tmp_ptr, sizeof(int), itmp, fptr);
            if (rtn_cnt != itmp) {                   /* A "real" problem now */
              sprintf(ErrBuf, "Error writing pt src corr file - ptsrc.corr.");
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              fclose(fptr);
              return(FAILURE); 
            }
            tmp_ptr += _steps_per_rev_mult;
          }
        } else {
          itmp = _crys_per_ring * _crys_per_ring;   /* Get size of array */
          rtn_cnt = fwrite(phist_data->ptsrc_corr, sizeof(int), itmp, fptr);
          if (rtn_cnt != itmp) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error writing pt src corr file - ptsrc.corr.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            fclose(fptr);
            return(FAILURE); 
          }
        }
        fclose(fptr);  
      }
    }
    
    /* Create the "singles" array and clear it */
    phist_data->singles = (float *) malloc((unsigned int) (_tot_blks * sizeof(float)));
    if (phist_data->singles == NULL) {
      sprintf(ErrBuf, " Memory allocation error for singles: %ul bytes.", 
              (unsigned int) (_tot_blks * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /*   and the current "singles" array and clear it */
    phist_data->current_singles = (float *) malloc((unsigned int) (_tot_blks * sizeof(float)));
    if (phist_data->current_singles == NULL) {
      sprintf(ErrBuf, " Memory allocation error for current singles: %ul bytes.", 
              (unsigned int) (_tot_blks * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /*   and the number of samples */
    phist_data->singles_samples = (int *) malloc((unsigned int) (_tot_blks * sizeof(int)));
    if (phist_data->singles_samples == NULL) {
      sprintf(ErrBuf, " Memory allocation error for singles_samples: %ul bytes.", 
              (unsigned int) (_tot_blks * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    
    /* Create the "raw singles" array and clear it */
    phist_data->raw_singles = (float *) malloc((unsigned int) (_tot_blks * sizeof(float)));
    if (phist_data->raw_singles == NULL) {
      sprintf(ErrBuf, " Memory allocation error for raw_singles (CFDs): %ul bytes.", 
              (unsigned int) (_tot_blks * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /*   and the current "raw singles" array and clear it */
    phist_data->current_raw_singles = (float *) malloc((unsigned int) (_tot_blks * sizeof(float)));
    if (phist_data->current_raw_singles == NULL) {
      sprintf(ErrBuf, " Memory allocation error for current raw singles (CFDs): %ul bytes.", 
              (unsigned int) (_tot_blks * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /*   and the number of samples */
    phist_data->raw_singles_samples = (int *) malloc((unsigned int) (_tot_blks * sizeof(int)));
    if (phist_data->raw_singles_samples == NULL) {
      sprintf(ErrBuf, " Memory allocation error for raw_singles_samples: %ul bytes.", 
              (unsigned int) (_tot_blks * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear singles and raw singles arrays */
    for (i = 0; i < _tot_blks; i++) {
      phist_data->singles[i] = 0.0;
      phist_data->current_singles[i] = 0.0;
      phist_data->singles_samples[i] = 0;
      phist_data->raw_singles[i] = 0.0;
      phist_data->current_raw_singles[i] = 0.0;
      phist_data->raw_singles_samples[i] = 0;
    } 
    
    /* Check for CMS deadtime correction */
    /* Create the "deadtime_delays" array, if needed, and clear it */
    if (_deadtime_type == SinglesEst) {
      phist_data->deadtime_delays = (int *) malloc((unsigned int) 
                                              tot_sino_size * sizeof(int));
      if (phist_data->deadtime_delays == NULL) {
        sprintf(ErrBuf, " Memory allocation error for deadtime randoms: %ul bytes.", 
                ((unsigned int) tot_sino_size * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
    }
    
    /* Create arrays for attenuation correction, if needed */
    if ((_output_mode == AttnData) || _remap_sino_in) {
      /* Create a float sinogram for conversion and correction purposes */
      phist_data->fsino = (float *) malloc((unsigned int) sino_size * sizeof(float));
      if (phist_data->fsino == NULL) {
        sprintf(ErrBuf, " Memory allocation error for float sinogram: %ul bytes.", 
                ((unsigned int) sino_size * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      /* Create the "float" sinogram for the blank */
      if (_nAxes == 1) {
        phist_data->blank = (float *) malloc((unsigned int) num_sinos * 
                                            tot_sino_size * sizeof(float));
        sprintf(ErrBuf, " Memory allocation error for blank: %ul bytes.", 
                ((unsigned int) num_sinos * tot_sino_size * sizeof(float)));
      } else {
        phist_data->blank = (float *) malloc((unsigned int) sino_size * 
                                           sizeof(float));
        sprintf(ErrBuf, " Memory allocation error for blank: %ul bytes.", 
                ((unsigned int) sino_size * sizeof(float)));
      }
      if (phist_data->blank == NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      
      /* Create the float sinogram for the attenuation correction */
      /* No smoothing AND no "big" block */
      if ((_nAxes == 1) || (_Smooth_Iters > 0)) {
        phist_data->attn = (float *) malloc((unsigned int) num_sinos * 
                                            tot_sino_size * sizeof(float));
        sprintf(ErrBuf, " Memory allocation error for attn: %ul bytes.", 
                ((unsigned int) num_sinos * tot_sino_size * sizeof(float)));
      } else { 
        phist_data->attn = (float *) malloc((unsigned int) sino_size * 
                                            sizeof(float));
        sprintf(ErrBuf, " Memory allocation error for attn: %ul bytes.", 
                ((unsigned int) sino_size * sizeof(float)));
      }
      if (phist_data->attn == NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      
      /* Check for scatter correcting TX sinogram */
      if (_tx_scatter_correct) {
        /* Create the "float" profile for the TX scatter */
        phist_data->scatter_profile = (float *) malloc((unsigned int) nprojs * 
                                           sizeof(float));
        if (phist_data->scatter_profile == NULL) {
          sprintf(ErrBuf, " Memory allocation error for scatter profile: %ul bytes.", 
                  ((unsigned int) nprojs * sizeof(float)));
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);     
        }
        /* Create the "float" scatter sinogram  */
        phist_data->scatter = (float *) malloc((unsigned int) sino_size * 
                                           sizeof(float));
        if (phist_data->scatter == NULL) {
          sprintf(ErrBuf, " Memory allocation error for scatter sinogram: %ul bytes.", 
                  ((unsigned int) sino_size * sizeof(float)));
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);     
        }
      }
    }
    
    
    /* Zero the sinogram array, if input not a TX sinogram file */
    if (!_TX_sino_in) {
      tmp_ptr = phist_data->sino;
      for (i = 0; i < (tot_sinos * _tot_Z); i++) {
        for (j = 0; j < sino_size; j++) {
          *tmp_ptr++ = 0;                  /* Clear it */
        }
      }
    }
    
    // DFN 09/10/04 Added support for temperatures */
    if (_temperature_sensors > 0) {
      /* Create the "int" array for the number of samples per sensors  */
      phist_data->temperature_samples = (int *) malloc((unsigned int) _temperature_sensors * 
                                         sizeof(int));
      if (phist_data->temperature_samples == NULL) {
        sprintf(ErrBuf, " Memory allocation error for temperature samples: %ul bytes.", 
                ((unsigned int) _temperature_sensors * sizeof(int)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      /* Create the "float" array for the temperatures  */
      phist_data->temperatures = (float *) malloc((unsigned int) _temperature_sensors * 
                                         sizeof(float));
      if (phist_data->temperatures == NULL) {
        sprintf(ErrBuf, " Memory allocation error for temperatures: %ul bytes.", 
                ((unsigned int) _temperature_sensors * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);     
      }
      
      /* Clear temperature arrays */
      for (i = 0; i < _temperature_sensors; i++) {
        phist_data->temperature_samples[i] = 0;
        phist_data->temperatures[i] = 0.0F;
      }
    }
    
    return(SUCCESS);
}


/* create_CMS_deadtime

     Subroutine which "creates" the CMS spatially varying deadtime 
    correction based on a singles estimate for each LOR. "phist_data" 
    contains the information for the current histogramming. NOTE that 
    the correction is NOT applied to the actual sinograms. Only the 
    correction values are determined. 
 
*/

int create_CMS_deadtime(pHist_Data phist_data)
{
    int i, j, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, ax, ay, bx, by;
    int r_theta, tot_crys;
    int ax_blk, bx_blk, ay_blk, by_blk;
    int ax_offset, ay_offset, by_offset;
    
    int num_sinos, tot_sinos, tot_sino_size, sino_ptr;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset;
    
    int *ltmp_ptr=NULL;
    
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL;
    int *sino_offset=NULL, *deadtime_delays=NULL;
    int *cur_sino=NULL, *tmp_ptr=NULL;
    
    float num_crys_per_blk, expected_delays, time_factor;
    float *singles=NULL;
    
    char ErrBuf[STRLEN];
    
    pSub_Hdr_Info psub_hdr = NULL;
    
    
    /* Check that "phist_data" is "real" */
    if (phist_data == NULL) return(FAILURE);    /* No structure? */
    
    /* Clear error flag */
    Errflg = SUCCESS;
    
    /* Get pointer to output file sub header */
    psub_hdr = &_pout_info->sub_hdr;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    /* Number of crystals per block */
    num_crys_per_blk = (float) (_axial_crys_per_blk * _trans_crys_per_blk);
    /* Compute timing factor for deadtime correction */
    time_factor = ((_timing_window * 1.0E-9F) * 
                   psub_hdr->frame_duration) / 
                   (num_crys_per_blk * num_crys_per_blk);
    
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    r_offset = phist_data->r_offset;    /* Radial offset */
    theta_offset = phist_data->theta_offset;/* Angular offset */
    rt_offset = phist_data->rt_offset;   /* "Both" radial and angular offset */
    sino_offset = phist_data->sino_offset; /* Sinogram offset */
    
    singles = phist_data->singles;         /* Total singles per block */
    deadtime_delays = phist_data->deadtime_delays;  /* Deadtime delays */
    
    /* Initialize our pointer arrays used to specify the sinograms */
    /* Do the BIG one first - the sinogram array */
    tot_sino_size = _tot_Z * sino_size;
    /* Setup offset for delays, if needed */
    switch (_delays_usage) {
      case NO_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* No offset for delay sino volume */
        break;
      case SUBTRACT_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* Offset to "trues" (p-d) sino vol */
        break;
      case SEPARATE_DELAYS:
      case SUBTRACT_GENERATED_DELAYS:
      case SEPARATE_GENERATED_DELAYS:
      default:
        num_sinos = 2;                  /* "2" sino volumes */
        delay_offset = tot_sino_size;   /* Offset to delays sino volume */
        break;
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //tot_sinos = _gating_bins * num_sinos;     /* Get "total" sinos in ALL gates */
    tot_sinos = num_sinos;     /* Get "total" sinos in SINGLE gates */
    
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    /* Allocate transaxial pointer offset arrays */
    itmp = 2;
    crys_shft = 1;
    while (itmp < _crys_per_ring)  {
      itmp *= 2;      /* Get pwr of 2 crystal number */
      crys_shft++;     /*   and get number of shifts */
    }
    crys_pwr2 = itmp;                        /* Save the "offset" */
    crys_pwr2_sq = crys_pwr2 * crys_pwr2;    /* Get the square */
    
    /* Allocate axial pointer offset arrays */
    itmp = 2;
    axial_shft = 1;
    /* while (itmp < (_axial_crys * _axial_crys)) { */
    while (itmp < _axial_crys) { 
      itmp *= 2;         /* Get pwr of 2 crystal number */
      axial_shft++;       /*   and get the "shift" */
    }
    axial_pwr2 = itmp;                   /* Save the "offset" */
    axial_pwr2_sq = axial_pwr2 * axial_pwr2;     /* Get the square */
    
    /* Zero the deadtime delays array */
    tmp_ptr = phist_data->deadtime_delays;
    for (i = 0; i < _tot_Z; i++) {
      for (j = 0; j < sino_size; j++) {
        *tmp_ptr++ = 0;                  /* Clear it */
      }
    }
    
    /* Total the estimated delays for a given LOR based on the 
       span and ring difference */
    for (ay = 0; ay < _axial_crys ; ay++) {
      /* Get current "a" axial block offset */
      ay_blk = (ay / _axial_crys_per_blk) * _num_trans_blks;
      for (by = 0; by < _axial_crys; by++) {
        /* Get current "b" axial block offset */
        by_blk = (by / _axial_crys_per_blk) * _num_trans_blks;
        /* Get the current "ay_offset" and "by_offset" in "delays" array */
        ay_offset = (ay << axial_shft) + by;
        by_offset = (by << axial_shft) + ay;
        for (ax = 0; ax < _crys_per_ring; ax++) {
          /* Get the current "a" transaxial block offset */
          ax_blk = ax / _trans_crys_per_blk;
          /* Get the current "ax_offset" in "delays" array */
          ax_offset = ax << crys_shft;
          for (bx = 0; bx < _crys_per_ring; bx++) {
            /* Get the current "b" transaxial block offset */
            bx_blk = bx / _trans_crys_per_blk;
            /* Get offsets */
            itmp = ax_offset + bx;          /* Transaxial position */
            /*
            if ((itmp < 0) || (itmp >= crys_pwr2_sq)) {
              fprintf(stderr, "Exceeded size of rt_offset: %d %d %d %d.\n",
                      ax, bx, itmp, crys_pwr2_sq);
              if (_acq_mode == ACQ_SINGLES) {
                fprintf(stderr, "  Pt src ax: %d.\n", _tx_ax);
              }
              return(FAILURE);
            }
            */
            r_theta = rt_offset[itmp];              /* Get transaxial offset */
            if (r_theta >= sino_size) {
              sprintf(ErrBuf, "Exceeded sino_size: %d.", r_theta);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
            } else if (r_theta != -1) {
              /* Approach to handle 3D histogramming correctly */
              
              if (theta_offset[itmp] < 0) {
                if ((ay - by) < 0) {
                  itmp = (by << axial_shft) + ay; 
                } else {
                  itmp = (ay << axial_shft) + by; 
                }
              } else {
                if ((ay - by) < 0) {
                  itmp = (ay << axial_shft) + by; 
                } else {
                  itmp = (by << axial_shft) + ay; 
                }
              }
              
              itmp = (ay << axial_shft) + by;        /* Axial position */
              if ((itmp < 0) || (itmp >= axial_pwr2_sq)) {
                sprintf(ErrBuf, "Exceeded size of sino_offset: %d %d.",
                        itmp, axial_pwr2_sq);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
                return(FAILURE);
              }
              sino_ptr = sino_offset[itmp];         /* Get axial offset */
              if (sino_ptr >= tot_sino_size) {
                sprintf(ErrBuf, "Exceeded _tot_Z: %d.", (sino_ptr / _tot_Z));
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              } else if (sino_ptr != -1) {
                if ((sino_ptr < 0) || (sino_ptr >= tot_sino_size)) {
                  if (_log_ptr != NULL) {
                    fprintf(_log_ptr, "Bad sino_ptr %d at event # %I64d.\n", 
                                    (sino_ptr + r_theta), _tot_coins);
                    fprintf(_log_ptr, "    sino_ptr: %d   r_theta: %d.\n", 
                                    sino_ptr, r_theta);
                  }
                  fprintf(stderr, "Bad sino_ptr %d at event # %I64d.\n", 
                                  (sino_ptr + r_theta), _tot_coins);
                  fprintf(stderr, "    sino_ptr: %d   r_theta: %d.\n", 
                                  sino_ptr, r_theta);
                }
                
                /* Calculate the estimated singles for this "LOR" */
                /* Compute "expected" randoms per LOR */
                expected_delays = ((singles[ay_blk + ax_blk] * 
                                   singles[by_blk + bx_blk]) * 
                                  time_factor) + 0.5F;
                /* Add current LOR expected delays to specified LOR */
                deadtime_delays[sino_ptr + r_theta] += (int) expected_delays;
              }
            }
          }
        }
      }
    }
    
    return(SUCCESS);
}
