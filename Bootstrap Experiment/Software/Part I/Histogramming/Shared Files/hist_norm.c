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
**   $Archive:   //CMSServer/PVCS/CCM/archives/Projects/Common/hist/hist_norm.c-arc  $
**  $Workfile:   hist_norm.c  $
**    $Author:   newport  $
**  $Revision:   1.1  $
**      $Date:   Apr 05 2005 14:25:54  $
**   $Modtime:   Apr 05 2005 10:58:06  $
**
*******************************************************************************/


/*

   hist_norm.c
   
    This file contains subroutines to do histogramming and output 
   of listmode data for normalizations for microPET. 
   
   NOTE: microPET is a registered trademark of Concorde Microsystems, Inc.
   
    The routines contained within this file are:

            main


*/

#define HIST_NORM_ROUTINES

/*   Include header for "support". Note that ALL globals and 
    structures are defined in this header file. */
#include "hist.h"
//#include "float.h"


/* output_norm

      This subroutine does the actually histogramming based on 
    parameters setup within the main routine. Both SSRB and 
    full 3D histogramming are supported. 

*/

int output_norm(pHist_Data phist_data, pData_Info pnorm_info)
{
    short int otemp[MAXTEMP];
    int i, j, k, l, ii, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size, out_sino_size;
    int cur_Z, cur_Axis, nSegs, off_Z, nprojs_d2, nprojs_d8;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, ax, ay, bx, by, cur_pr, avg_cnt, below_avg, at_avg, above_avg;
    int del_off, ssrb_pl, del_axis, cur_axis, del_rc;
    int tot_crys, study_inter_cnt, itmpA, itmpB;
    int cur_view, local_events[2], hist_avg[1000];
    
    int num_sinos, tot_sinos, tot_sino_size, lmin, lmax;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, rtn_cnt, eff_tot;
    
    int *crys_hist=NULL, *ltmp_ptr=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *sino=NULL, *cur_sino=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    
    float pl_src[MAXPROJS], f1[MAXTEMP], f2[MAXTEMP];
    float rtmp, stmp, smin, smax, scnts, scnts_tmp, savg, frmin, frmax, c_o_m;
    float blmin, blmax, frscale, decay_factor, gating_factor;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    
    double del_t;
    time_t t0, t1;
    
    char str0[STRLEN], ErrBuf[STRLEN], *ErrStr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    
    FILE *fptr;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &pnorm_info->main_hdr;
    psub_hdr = &pnorm_info->sub_hdr;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                    /* Get # of projection elements */
    nprojs_d2 = nprojs / 2;                 /*    and 1/2 of projections */
    nprojs_d8 = nprojs / 8;                 /*    and 1/8 of projections */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                    /*   and # of transaxial angles */
    sino_size = nangs * nprojs;             /*   sinogram size */
    /* Check for remapping */
    if (_remap)  out_sino_size = _remap_sino_size;
    else out_sino_size = sino_size;
    
    sprintf(ErrBuf, "Nprojs: %d  nangs: %d   sino_size: %d.", 
            nprojs, nangs, sino_size);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    
    /* Set local pointers to pointers inside the histogram data 
       structure. This simplies the conversion of this code */
    /* Pointers for Z elements information */
    z_elems = phist_data->z_elems;     /* Number of Z elements per segment */
    del_z = phist_data->del_z;       /* Total of Z elements UP TO segment */
    /* Pointers for crystal and block histograms - normalization stuff
       in particular, the component-based normalization */
    crys_hist = phist_data->crys_hist;   /* Crystal histogram array */
    blk_hist = phist_data->blk_hist;    /* Block histogram array */
    blk_avg = phist_data->blk_avg;     /* "Average" of block histogram array */
    crys_inter = phist_data->crys_inter;  /* Crystal interference array */
    crys_avg = phist_data->crys_avg;    /* "Average" of crystal interference */
    bucket_hist = phist_data->bucket_hist;   /* TX bucket histogram array */
    geom_profile = phist_data->geom_profile;    /* Geometric profile */
    /* Pointers for the "mean" counts for normalization */
    avg_theta_cnt = phist_data->avg_theta_cnt; /* "Average" counts in each theta */
    avg_Z_cnt = phist_data->avg_Z_cnt;     /* "Average" counts in each plane */
    avg_seg_cnt = phist_data->avg_seg_cnt; /* "Average" counts in each segment */
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    r_offset = phist_data->r_offset;    /* Radial offset */
    theta_offset = phist_data->theta_offset;/* Angular offset */
    rt_offset = phist_data->rt_offset;   /* "Both" radial and angular offset */
    sino_offset = phist_data->sino_offset; /* Sinogram offset */
    /* Pointers for singles rates and number of samples */
    ptsrc_corr = phist_data->ptsrc_corr;      /* Point source correction array */
    singles_samples = phist_data->singles_samples; /* Number of singles samples */
    singles = phist_data->singles;         /* Total singles per block */
    raw_singles_samples = phist_data->raw_singles_samples; /* Number of "raw" singles samples */
    raw_singles = phist_data->raw_singles;         /* Total "raw" singles per block */
    deadtime_delays = phist_data->deadtime_delays;  /* Deadtime delays */
    /* Pointers for actual histogramming arrays */
    sino = phist_data->sino;        /* Integer histogram (sinograms) */
    fsino = phist_data->fsino;       /* Float sinograms */
    blank = phist_data->blank;       /* Float blank sinogram */
    attn = phist_data->attn;        /* Float attenuation correction */
    
    /* Get number of "segments" */
    nSegs = (2 * _nAxes) - 1;
    
    /* Setup size info */
    tot_sino_size = _tot_Z * sino_size;
    /* Setup offset for delays, if needed */
    switch (_delays_usage) {
      case NO_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* No offset for delay sino volume */
        local_events[0] = PROMPTS;      /* Setup "event types" */
        local_events[1] = PROMPTS;      /*   "really" not used */
        break;
      case SUBTRACT_DELAYS:
      case SUBTRACT_GENERATED_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* Offset to "trues" (p-d) sino vol */
        local_events[0] = TRUES;        /* Setup "event types" */
        local_events[1] = TRUES;      /*   "really" not used */
        break;
      case SEPARATE_DELAYS:
      case SEPARATE_GENERATED_DELAYS:
      default:
        num_sinos = 2;                  /* "2" sino volumes */
        delay_offset = tot_sino_size;   /* Offset to delays sino volume */
        local_events[0] = PROMPTS;      /* Setup "event types" */
        local_events[1] = DELAYS;
        break;
    }
    /* Always do prompts and delays separate, regardless of "delays_usage" */
    if ((_output_mode != NormData) && !_limited_memory) {
      num_sinos = 2;                    /* "2" sino volumes */
      delay_offset = tot_sino_size;     /* Offset to delays sino volume */
    }
    /* Check to see if it's "singles" */
    if (_acq_mode == ACQ_SINGLES) {
      local_events[0] = SINGLES;        /* Setup "event types" */
      local_events[1] = SINGLES;        /*   "really" not used */    
      /* If singles, ONLY "prompts" are needed */
      num_sinos = 1;                  /* Only "1" sino volume */
      delay_offset = 0;               /* No offset for delay sino volume */
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //tot_sinos = _gating_bins * num_sinos;     /* Get "total" sinos in ALL gates */
    tot_sinos = num_sinos;     /* Get "total" sinos in SINGLE gates */
    
    /* Count for crystal interference arrays */
    study_inter_cnt = nprojs * _trans_crys_per_blk;
    
    /* Calculate count for transaxial pointer offset arrays */
    itmp = 2;
    crys_shft = 1;
    while (itmp < _crys_per_ring)  {
      itmp *= 2;      /* Get pwr of 2 crystal number */
      crys_shft++;     /*   and get number of shifts */
    }
    crys_pwr2 = itmp;                        /* Save the "offset" */
    crys_pwr2_sq = crys_pwr2 * crys_pwr2;    /* Get the square */
    
    /* Calculate count for axial pointer offset arrays */
    itmp = 2;
    axial_shft = 1;
    /* while (itmp < (_axial_crys * _axial_crys)) { */
    while (itmp < _axial_crys) { 
      itmp *= 2;         /* Get pwr of 2 crystal number */
      axial_shft++;       /*   and get the "shift" */
    }
    axial_pwr2 = itmp;                   /* Save the "offset" */
    axial_pwr2_sq = axial_pwr2 * axial_pwr2;     /* Get the square */
    
    /* "Clear" the decay and gating factors */
    decay_factor = 1.0F;
    gating_factor = 1.0F;
    
    /* Get pointer to starting sino */
    cur_sino = sino; 
         
    /* Check crystal efficiencies for < 0 and get total (NOTE only for "trues") */
    eff_tot = 0;
    for (i = 0; i < (_axial_crys * _crys_per_ring); i++) {
      if (crys_hist[i] < 0) crys_hist[i] = 0;
      eff_tot += crys_hist[i];
    }
    
    /* Quick and dirty..., but works... */
    if (_norm_sino_in) {
      /* Get the input scale factor */
      frscale = _plist_info->sub_hdr.scale_factor;
      /* Assume that we're doing ONLY a frame at a time. */
      /*   So, read a frame's worth of data from the input blank sinogram */
      for (k = 0; k < _tot_Z; k++) {
        /* Get pointer to current sinogram */
        tmp_ptr = &sino[k * sino_size];
        //ftmp_ptr = &fsino[k * sino_size];
        /* First read the current blank sinogram -- do the "int" */
        rtn_cnt = Data_Read(_plist_info, (char *) tmp_ptr, 
                            PROC_INT, sino_size);
        //rtn_cnt = Data_Read(_plist_info, (char *) ftmp_ptr, 
        //                    PROC_FLOAT, sino_size);
        if (rtn_cnt != sino_size) {     /* Check for errors */
          ErrStr = Data_Error(_plist_info);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }
    
    /* Calculate normalization from either a cylinder or the 
       rotating point source.
    */
    if (_cyl_norm) {
      sprintf(ErrBuf, "Generating cylinder normalization.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      /* Calculate normalization from cylinder, including 
         correction for attenuation. Convert data to represent 
         a rotating plane source and find min, max, total, and 
         average. Generate norm as average/value. 
      */
      /* The first step is to find the "center" of the cylinder 
         at different planes to "orient" the cylinder norm. Use 
         planes 1/3 and 2/3 into axial FOV and combine 3 adjacent 
         planes for a few more statistics. The "center" is found 
         using the "center of masses".
      */
      for (i = 0; i < (nprojs / 2); i++) {
        /* Get current length "through" cylinder*/
        rtmp = ((float) i + 0.5F) * (_trans_pitch / 2.0F);    /* Current "x" */
        if (rtmp < _ptsrc_radius) {
          rtmp = (2.0F * (float) sqrt((_ptsrc_radius * _ptsrc_radius) - 
                            (rtmp * rtmp))) / 10.0F;
          pl_src[(nprojs / 2) + i] = 1.0F / rtmp;
          rtmp = (float) exp(DEF_MU * rtmp);        /* Get attn corr value */
          pl_src[(nprojs / 2) + i] *= rtmp;
          pl_src[(nprojs / 2) - i - 1] = pl_src[(nprojs / 2) + i];
        } else {        /* Set norm value to 0.0 outside the cylinder */
          pl_src[(nprojs / 2) + i] = 0.0F;
          pl_src[(nprojs / 2) - i - 1] = 0.0F; 
        }
      }
      /* Setup the "un-arc correcting" */
      Setup_Model_Arc_Correction(_pModel, nprojs, otemp, f1, f2, FALSE);
      /* Do the "un-arc correction" */
      /* Unarc_Correction(nprojs, pl_src, otemp, f1, f2, FALSE); */ 
      /* Clear the block efficiency histogram, just in case */
      izero(blk_hist, tot_crys);
      /* Output each sinogram */
      /* fwrite(pl_src, sizeof(float), nprojs, out); */
      if (_norm_type == PLANE_NORM) {
        /* It's just an inversion */
        for (i = 0; i < num_sinos; i++) {
          smin = LARGEF;              /* Reset all min, max, etc. */
          smax = NLARGEF;
          scnts = 0.0F;
          savg = 0.0F;
          off_Z = 0;
          for (j = 0; j < nSegs; j++) {
            /* Clear current average count */
            avg_seg_cnt[j] = 0.0F;
            cur_Axis = (j + 1) / 2;     /* Get current axis */
            /* Get # of planes in current segment */
            if (j == 0) cur_Z = _max_Z;
            else cur_Z = z_elems[cur_Axis];
            for (k = 0; k < cur_Z; k++) {
              /* Clear current average count */
              avg_Z_cnt[k] = 0.0F;
              for (l = 0; l < nangs; l++) {
                /* Get current "crystal" position in array */
                cur_view = (l % _trans_crys_per_blk) * nprojs;
                /* Clear current average count */
                avg_theta_cnt[l] = 0.0F;
                scnts_tmp = 0.0F;
                /* Get pointer to current position */
                tmp_ptr = &sino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                c_o_m = icenter_of_mass(tmp_ptr, nprojs_d8, nprojs);
                rtmp = c_o_m - (float) nprojs_d2;
                del_rc = (int) rtmp;
                for (ii = 0; ii < nprojs; ii++) {
                  /* Add to current block histogram */
                  blk_hist[cur_view + ii] += *tmp_ptr;
                  blk_avg[ii] += *tmp_ptr;
                  if (((ii + del_rc) >= 0) && ((ii + del_rc) < nprojs)) {
                    rtmp = (float) *tmp_ptr * pl_src[ii + del_rc];
                  } else rtmp = 0.0F;
                  if (rtmp <= 0.0F) rtmp = 0.0F;
                  if (rtmp < smin) smin = rtmp;
                  if (rtmp > smax) smax = rtmp;
                  scnts_tmp += rtmp;
                  *ftmp_ptr = rtmp;
                  tmp_ptr++;
                  ftmp_ptr++;
                }
                /* Calculate "theta" mean and set norm */
                avg_theta_cnt[l] = scnts_tmp / (float) nprojs;
                /* Add to "plane" mean */
                avg_Z_cnt[k] += avg_theta_cnt[l];
                /* Get pointer to current position */
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                /* Set current theta norms... */
                for (ii = 0; ii < nprojs; ii++) {
                  if (avg_theta_cnt[l] > 0.0F) {
                    *ftmp_ptr = (*ftmp_ptr / avg_theta_cnt[l]);
                  } else {
                    *ftmp_ptr = 0.0F;
                  }
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0F;
                  ftmp_ptr++;
                }
              }
              /* Calculate current "plane" mean and set norm */
              avg_Z_cnt[k] = (avg_Z_cnt[k] / (float) nangs);
              /* Add to "segment" mean */
              avg_seg_cnt[j] += avg_Z_cnt[k];
              /* "Fix" norm for all angles */
              for (l = 0; l < nangs; l++) {
                /* Calculate current "theta" norm...  */
                if (avg_Z_cnt[k] > 0.0F) {
                  avg_theta_cnt[l] = (avg_theta_cnt[l] / avg_Z_cnt[k]);
                } else {
                  avg_theta_cnt[l] = 0.0F;
                }
                /* Get pointer to current position */
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                /* Set current theta norms... */
                for (ii = 0; ii < nprojs; ii++) {
                  *ftmp_ptr = (*ftmp_ptr * avg_theta_cnt[l]);
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                  ftmp_ptr++;
                }
              }
            }
            /* Calculate current "segment" mean and set norm */
            avg_seg_cnt[j] = (avg_seg_cnt[j] / (float) cur_Z);
            /* Add to current "sino" mean */
            savg += avg_seg_cnt[j];
            /* "Fix" norm for all planes... */
            for (k = 0; k < cur_Z; k++) {
              /* Calculate current "plane" norm */
              avg_Z_cnt[k] = (avg_Z_cnt[k] / avg_seg_cnt[j]);
              /* Get pointer to current position */
              ftmp_ptr = &fsino[(i * tot_sino_size) + 
                              ((off_Z + k) * sino_size)];
              /* Set current sinogram norms... */
              for (l = 0; l < sino_size; l++) {
                *ftmp_ptr = (*ftmp_ptr * avg_Z_cnt[k]);
                if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                ftmp_ptr++;
              }
            }
            /* Get "new" offset */
            off_Z += cur_Z;
          }
          /* Calculate current "sinogram" mean and set norm */
          savg = (savg / (float) nSegs);
          /* Zero offset */
          off_Z = 0;
          /* Get crystal interference pattern */
          for (j = 0; j < _trans_crys_per_blk; j++) {
            /* Get current "crystal" position in array */
            cur_view = j * nprojs;
            for (k = 0; k < nprojs; k++) {
              if (blk_avg[k] > 0) {
                rtmp = (float) blk_hist[cur_view + k] / (float) blk_avg[k]; 
              } else {
                rtmp = 0.0; 
              }
              crys_inter[cur_view + k] = rtmp;
            }
          }
          for (j = 0; j < study_inter_cnt; j++) {
            crys_inter[j] *= (float) _trans_crys_per_blk;
          }
          /* Calculate correction for geometry */
          sprintf(ErrBuf, "Calculating geometric correction.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          for (j = 0; j < _trans_crys_per_blk; j++) {
            /* Get current "crystal" position in array */
            cur_view = j * nprojs;
            for (k = 0; k < nprojs; k++) {
              rtmp = (float) blk_hist[cur_view + k] * crys_inter[cur_view + k];
              crys_avg[k] += (rtmp * pl_src[k]);
            }
          }
          /* Apply correction for geometry to crystal interference pattern */
          stmp = 0.0;
          for (j = 0; j < _trans_crys_per_blk; j++) {
            /* Get current "crystal" position in array */
            cur_view = j * nprojs;
            for (k = 0; k < nprojs; k++) {
              rtmp = crys_avg[k] * crys_inter[cur_view + k];
              if (rtmp <= 0.0) rtmp = 0.0;
              stmp += rtmp;
              crys_inter[cur_view + k] = rtmp;
            }
          }
          stmp = (stmp / (float) study_inter_cnt);    /* Calc average */
          /* Scale crystal interfence pattern based on average */
          if (stmp > 0.0) {
            for (j = 0; j < study_inter_cnt; j++) {
              crys_inter[j] = (crys_inter[j] / stmp);
            } 
          }
      
          /* Output crystal interference pattern, if needed */
          if (_crys_ptr != NULL) {
            sprintf(ErrBuf, "Writing crystal interference data.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s\n", ErrBuf);
            rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                             study_inter_cnt, _crys_ptr);
            if (rtn_cnt != study_inter_cnt) {
              sprintf(ErrBuf, "Error writing crystal interference file.");
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              return(FAILURE);
            } 
          }
          /* "Fix" norm for all segments */
          for (j = 0; j < nSegs; j++) {
            cur_Axis = (j + 1) / 2;     /* Get current axis */
            /* Get # of planes in current segment */
            if (j == 0) cur_Z = _max_Z;
            else cur_Z = z_elems[cur_Axis];
            /* Calculate current "segment" norm */
            if (savg > 0.0) {
              avg_seg_cnt[j] = avg_seg_cnt[j] / savg;
            } else {
              avg_seg_cnt[j] = 0.0;
            }
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                              (off_Z * sino_size)];
            /* Set current segment norms... */
            for (k = 0; k < cur_Z; k++) {
              for (l = 0; l < nangs; l++) {
                /* Get current "crystal" position in array */
                cur_view = (l % _trans_crys_per_blk) * nprojs;
                for (ii = 0; ii < nprojs; ii++) {
                  /*
                  *ftmp_ptr = (*ftmp_ptr * crys_inter[cur_view + ii] * 
                                           avg_seg_cnt[j]); */
                  *ftmp_ptr = (*ftmp_ptr * avg_seg_cnt[j]);
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                  ftmp_ptr++;
                }
              }
            }
            /* Get "new" offset */
            off_Z += cur_Z;
          }
        }
        /* "Norm" counts have been calculated and set, now
           calculate the "true" normalization values */
        for (i = 0; i < num_sinos; i++) {
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (*ftmp_ptr > MIN_NORM) *ftmp_ptr = (1.0F / *ftmp_ptr);
            else *ftmp_ptr = _out_of_bounds_norm;
            /* if (*ftmp_ptr > MIN_NORM) *ftmp_ptr = (1.0F / *ftmp_ptr); */
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                          smin, smax, scnts, savg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        }
      } else {
        /* Norm as "component"-based */
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, "Generating cylinder component normalization.\n");
          fprintf(_log_ptr, "Calculating crystal interference correction.\n");
        }
        fprintf(stdout, "Generating cylinder component normalization.\n");
        fprintf(stdout, "Calculating crystal interference correction.\n");
        fzero(f1, MAXTEMP);
        fzero(f2, MAXTEMP);
        /* calculate the crystal interference pattern and average */
        for (i = 0; i < num_sinos; i++) {
          tmp_ptr = &sino[i * tot_sino_size];   /* Set pointers to sinos */
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < _tot_Z; j++) {
            scnts_tmp = 0.0;
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              c_o_m = icenter_of_mass(tmp_ptr, nprojs_d8, nprojs);
              //c_o_m = center_of_mass(ftmp_ptr, nprojs_d8, nprojs);
              rtmp = c_o_m - (float) nprojs_d2;
              del_rc = (int) rtmp;
              for (l = 0; l < nprojs; l++) {
                
                blk_hist[cur_view + l] += *tmp_ptr;
                blk_avg[l] += *tmp_ptr;
                if (((l + del_rc) >= 0) && ((l + del_rc) < nprojs)) {
                  rtmp = (float) *tmp_ptr * pl_src[l + del_rc];
                } else rtmp = 0.0;
                
                /*
                f1[cur_view + l] += (int) *ftmp_ptr;
                f2[l] += (int) *ftmp_ptr;
                if (((l + del_rc) >= 0) && ((l + del_rc) < nprojs)) {
                  rtmp = *ftmp_ptr * pl_src[l + del_rc];
                } else rtmp = 0.0;
                */
                *ftmp_ptr = rtmp;
                tmp_ptr++;
                ftmp_ptr++;
              }
            }
          }
        }
        /* Get crystal interference pattern */
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            if (blk_avg[j] > 0) {
              rtmp = (float) blk_hist[cur_view + j] / (float) blk_avg[j];
            }
            /*
            if (f2[j] > 0) {
              rtmp = f1[cur_view + j] / f2[j]; 
            } else {
              rtmp = 0.0; 
            }
            */
            crys_inter[cur_view + j] = rtmp;
          }
        }
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter[i] *= (float) _trans_crys_per_blk;
        }
        /* Calculate correction for geometry */
        sprintf(ErrBuf, "Calculating geometric correction.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            rtmp = (float) blk_hist[cur_view + j] * crys_inter[cur_view + j];
            //rtmp = f1[cur_view + j] * crys_inter[cur_view + j];
            crys_avg[j] += (rtmp * pl_src[j]);
          }
        }
        /* Apply correction for geometry to crystal interference pattern */
        smin = LARGEF;              /* Reset all min, max, etc. */
        smax = NLARGEF;
        savg = 0.0;
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            rtmp = crys_avg[j] * crys_inter[cur_view + j];
            if (rtmp <= 0.0) rtmp = 0.0;
            if (rtmp < smin) smin = rtmp;
            if (rtmp > smax) smax = rtmp;
            savg += rtmp;
            crys_inter[cur_view + j] = rtmp;
          }
        }
        savg = (savg / (float) study_inter_cnt);    /* Calc average */
        /* Scale crystal interfence pattern based on average */
        if (savg > 0.0) {
          for (i = 0; i < study_inter_cnt; i++) {
            crys_inter[i] = (crys_inter[i] / savg);
          } 
        }
      
        /* Output crystal interference pattern, if needed */
        if (_crys_ptr != NULL) {
          sprintf(ErrBuf, "Writing crystal interference data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                           study_inter_cnt, _crys_ptr);
          if (rtn_cnt != study_inter_cnt) {
            sprintf(ErrBuf, "Error writing crystal interference file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          } 
        }
   
        /* Now calculate the normalization for current span/ring difference */
        sprintf(ErrBuf, "Generating normalization from components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Check for an "input" sinogram */
        if (_norm_sino_in) {
          /* Clear the sinograms */
          for (i = 0; i < num_sinos; i++) {   
            ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
            for (j = 0; j < _tot_Z; j++) {
              fzero(ftmp_ptr, sino_size);
              ftmp_ptr += sino_size;
            }
          }
        }
        /* Fill in the axial offset arrays */
        ftmp_ptr = fsino;
        rtmp = (float) eff_tot / (float) (_axial_crys * _crys_per_ring);
        rtmp = (rtmp * rtmp);
        if (rtmp <= 0.0) {
          sprintf(ErrBuf, "Error with crystal efficiencies.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
    
        /* Get the axial offset */
        for (ay = 0; ay < _axial_crys; ay++) {
          for (by = 0; by < _axial_crys; by++) {
            ssrb_pl = ay + by;                  /* Get SSRB plane value */    
            if (_bin_type == SSRB) {
              if (_span == 1) ssrb_pl /= 2;     /* Check for directs only */
              del_off = ay - by;                /* Get ring diff */
              if (del_off < 0) del_off *= -1;   /* Absolutely */ 
              if (del_off <= _max_rd) {
                itmp = ssrb_pl * sino_size;     /* Set sinogram offset (plane) */ 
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
                del_off = ssrb_pl - ((_max_Z - z_elems[del_axis]) / 2);
                if (cur_axis < 0) {
                  /* Set sinogram offset for negative axis */
                  itmp = del_off + del_z[del_axis] + z_elems[del_axis];
                } else {
                  /* Set sinogram offset */
                  itmp = del_off + del_z[del_axis];
                }
                itmp *= sino_size;  /*  include sino size */ 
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
                  itmp = del_off + del_z[del_axis] + z_elems[del_axis];
                } else {
                  /* Set sinogram offset */
                  itmp = del_off + del_z[del_axis];
                }
                itmp *= sino_size;  /*  include sino size */ 
              } 
            }
            
            /* Get the transaxial offset */
            itmpB = ((_crys_per_ring * 3) / 4);            /* Get starting crystals */
            /* "Fix" the intrinsic rotation due to block positioning */
            itmpB += _intrinsic_crystal_offset; 
            if (itmpB >= _crys_per_ring) itmpB -= _crys_per_ring;
            if (itmpB < 0) itmpB += _crys_per_ring;         /*   or the "other" way */
            itmpA = itmpB + 1;
            for (i = 0; i < nangs; i++) {
              ax = itmpA;                              /* Get starting crystals */
              bx = itmpB;
              for (j = 0; j < _crys_per_ring - 1; j++) {
                if (ax >= _crys_per_ring) ax -= _crys_per_ring; /* Get "correct" crystal */
                if (ax < 0) ax += _crys_per_ring;               /* Get "correct" crystal */
                if (bx >= _crys_per_ring) bx -= _crys_per_ring; /* Get "correct" crystal */
                if (bx < 0) bx += _crys_per_ring;               /* Get "correct" crystal */
    
                /* fprintf(stdout, "%d %d %d %d\n", j, i, ax, bx); */
    
                /* Do ONLY the selected range of projection elements */
                if ((j >= (del_trim - 1)) && (j < (_crys_per_ring - del_trim - 1))) {
                  cur_pr = j - del_trim + 1;
                  /*
                  fprintf(stdout, " Angle: %d  proj: %d  ax: %d  bx: %d.\n", 
                                  i, cur_pr, ax, bx);
                  */
                  /* Add norm value to others */
                  ftmp_ptr[itmp + (i * nprojs) + cur_pr] += 
                              ((float) (crys_hist[ax] * crys_hist[bx]) / 
                               rtmp);
                }
                if (((j / 2) * 2) == j) {
                  ax++;
                } else {
                  bx--;
                }
    
              }
              /* Increment crystal values for next angle */
              itmpA++;
              itmpB++;
            }
          }
        }
        /* Check for output of detector efficiency norm into file */
        if (_debug & DEBUG_COMP_NORM) {
          if (_local) strcpy(str0, _ldrive);
          else strcpy(str0, _rdrive);
          strcat(str0, _test_dir);
          strcat(str0, det_norm_file);
          sprintf(ErrBuf, "Opening detector eff norm file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          /* Open the file by just doing a write with "w+b" */
          fptr = fopen(str0, "wb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening detector eff norm file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE); 
          }
          /* Output each detector efficiency sinogram */
          for (i = 0; i < num_sinos; i++) {   
            ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
            for (j = 0; j < _tot_Z; j++) {
              rtn_cnt = fwrite(ftmp_ptr, sizeof(float), sino_size, fptr);
              if (rtn_cnt != sino_size) {       /* A "real" problem now */
                sprintf(ErrBuf, "Error writing detector eff norm file - %s.", str0);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
                fclose(fptr);
                return(FAILURE); 
              }
              ftmp_ptr += sino_size;
            }
          }
          fclose(fptr);  
        }
        /* Now "correct" for geometry and compute actual norm */
        for (i = 0; i < num_sinos; i++) {
          smin = LARGEF;              /* Reset all min, max, etc. */
          smax = NLARGEF;
          scnts = 0.0;
          savg = 0.0;   
          ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
          for (j = 0; j < _tot_Z; j++) {
            avg_cnt = 0;
            scnts_tmp = 0.0;
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              for (l = 0; l < nprojs; l++) {
                rtmp = crys_inter[cur_view + l] * (*ftmp_ptr);
                if (rtmp <= 0.0) rtmp = 0.0;
                else avg_cnt++;
                if (rtmp < smin) smin = rtmp;
                if (rtmp > smax) smax = rtmp;
                scnts_tmp += rtmp;
                *ftmp_ptr = rtmp;
                ftmp_ptr++;
              }
            }
            //savg += (scnts_tmp / (float) sino_size);
            if (avg_cnt > 0) {
              savg += (scnts_tmp / (float) avg_cnt);
            }
            scnts += scnts_tmp;
          }
          /* The data has been converted and min/max/total found. 
             Now do the average and compute norm */
          /* savg = scnts / (float) (tot_sino_size); */
          savg = (savg / (float) _tot_Z);
          if (savg <= 0.0) savg = 1.0;
          /* Find the number of points above/at/below average */
          above_avg = 0;
          at_avg = 0;
          below_avg = 0;
          izero(hist_avg, 1000);
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            rtmp = *ftmp_ptr;
            if (rtmp > savg) above_avg++;
            else if (rtmp == savg) at_avg++;
            else below_avg++;
            if (smax != 0.0F) {
              scnts = (rtmp / smax) * 999.0F;
              k = (int) scnts;
              if (k < 0) hist_avg[0]++;
              else if (k < 1000) hist_avg[k]++;
              else hist_avg[999]++;
            }
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "Avg: %f  below avg: %ld  at avg: %ld  above avg: %ld.", 
                           savg, below_avg, at_avg, above_avg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          /* Open the file by just doing a write with "w+b" */
          //fptr = fopen("hist_avg.dat", "wb");     /* Open the file */
          //if (fptr == NULL) {                   /* A "real" problem now */
          //  fprintf(stderr, "Error opening avg hist - %s.\n", "hist_avg");
          //  return(FAILURE); 
          //}
          //rtn_cnt = fwrite((char *) hist_avg, sizeof(int), 1000, fptr);
          //if (rtn_cnt != 1000) {                   /* A "real" problem now */
          //  fprintf(stderr, "Error writing avg hist file - %s.\n", "hist_avg");
          //  fclose(fptr);
          //  return(FAILURE); 
          //}
          //fclose(fptr);
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (savg > 0.0) {
              rtmp = *ftmp_ptr / savg;
            } else {
              rtmp = 0.0;
            }
            if (rtmp < MIN_NORM) *ftmp_ptr = 0.0;
            //if (rtmp > 0.01) *ftmp_ptr = rtmp;
            //else *ftmp_ptr = 1.0;
            //if (rtmp > MIN_NORM) *ftmp_ptr = (savg / *ftmp_ptr);
            //else *ftmp_ptr = 1.0;
            ftmp_ptr++;
          }
          /* Recompute average */
          savg = 0.0;   
          ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
          for (j = 0; j < _tot_Z; j++) {
            avg_cnt = 0;
            scnts_tmp = 0.0;
            for (k = 0; k < sino_size; k++) {
              rtmp = *ftmp_ptr;
              if (rtmp <= 0.0) rtmp = 0.0;
              else avg_cnt++;
              scnts_tmp += rtmp;
              ftmp_ptr++;
            }
            //savg += (scnts_tmp / (float) sino_size);
            if (avg_cnt > 0) {
              savg += (scnts_tmp / (float) avg_cnt);
            }
          }
          /* Now do the average and compute norm */
          /* savg = scnts / (float) (tot_sino_size); */
          savg = (savg / (float) _tot_Z);
          if (savg <= 0.0) savg = 1.0F;
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (savg > 0.0F) {
              rtmp = *ftmp_ptr / savg;
            } else {
              rtmp = 0.0F;
            }
            if (rtmp > MIN_NORM) *ftmp_ptr = 1.0F / rtmp;
            else *ftmp_ptr = _out_of_bounds_norm;
            //if (rtmp > MIN_NORM) *ftmp_ptr = (savg / *ftmp_ptr);
            //else *ftmp_ptr = 1.0F;
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                          smin, smax, scnts, savg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        } 
      }
    } else {
      /* Generate the "correction" of a rotating pt src to a "plane" src */
      for (i = 0; i < nprojs; i++) {
        itmp = i - nprojs_d2;
        if (itmp < 0) itmp *= -1;
        rtmp = _radius * _radius;
        rtmp = rtmp / (_ptsrc_radius * _ptsrc_radius);
        rtmp *= (((float) sin(_PI * (float) itmp / (float) _crys_per_ring)) * 
                 ((float) sin(_PI * (float) itmp / (float) _crys_per_ring)));
        if (rtmp < 1.0) {
          rtmp = (float) sqrt(1.0F - rtmp); 
        } else {
          rtmp = 0.0F; 
        }
        pl_src[i] = rtmp;
      }
      /* Calculate normalization from rotating point source. Convert 
         data to represent a rotating plane source and find min, max, 
         total, and average. Generate norm as average/value. 
      */
      if (_norm_type == PLANE_NORM) {   /* Norm as "inverse" of plane */
        sprintf(ErrBuf, "Generating point source inverse normalization.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Now "correct" for geometry and compute actual norm */
        for (i = 0; i < num_sinos; i++) {
          smin = LARGEF;              /* Reset all min, max, etc. */
          smax = NLARGEF;
          scnts = 0.0;
          savg = 0.0;
          off_Z = 0;
          for (j = 0; j < nSegs; j++) {
            /* Clear current average count */
            avg_seg_cnt[j] = 0.0;
            cur_Axis = (j + 1) / 2;     /* Get current axis */
            /* Get # of planes in current segment */
            if (j == 0) cur_Z = _max_Z;
            else cur_Z = z_elems[cur_Axis];
            for (k = 0; k < cur_Z; k++) {
              /* Clear current average count */
              avg_Z_cnt[k] = 0.0;
              for (l = 0; l < nangs; l++) {
                /* Get current "crystal" position in array */
                cur_view = (l % _trans_crys_per_blk) * nprojs;
                /* Clear current average count */
                avg_theta_cnt[l] = 0.0;
                scnts_tmp = 0.0;
                /* Get pointer to current position */
                tmp_ptr = &sino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                for (ii = 0; ii < nprojs; ii++) {
                  /* Add to current block histogram */
                  blk_hist[cur_view + ii] += *tmp_ptr;
                  blk_avg[ii] += *tmp_ptr;
                  /* Correct for "cylinder" */
                  rtmp = (float) *tmp_ptr * pl_src[ii];
                  if (rtmp <= 0.0) rtmp = 0.0;
                  if (rtmp < smin) smin = rtmp;
                  if (rtmp > smax) smax = rtmp;
                  scnts_tmp += rtmp;
                  *ftmp_ptr = rtmp;
                  tmp_ptr++;
                  ftmp_ptr++;
                }
                /* Add to total */
                scnts += scnts_tmp;
                /* Calculate "theta" mean and set norm */
                avg_theta_cnt[l] = scnts_tmp / (float) nprojs;
                /* Get pointer to current position */
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                /* Set current theta norms... */
                /* DFN 11/26/2002 Modified theta norms for "out-of-bounds" points 
                                    to be the "0.0" at the given angle, at this point */
                for (ii = 0; ii < nprojs; ii++) {
                  //*ftmp_ptr = (*ftmp_ptr / scnts_tmp);
                  if (avg_theta_cnt[l] > 0.0) {
                    *ftmp_ptr = (*ftmp_ptr / avg_theta_cnt[l]);
                  } else {
                    *ftmp_ptr = 0.0;
                  }
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                  //if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 1.0;
                  ftmp_ptr++;
                }
                /* Add to "plane" mean */
                avg_Z_cnt[k] += avg_theta_cnt[l];
              }
              /* Calculate current "plane" mean and set norm */
              avg_Z_cnt[k] = (avg_Z_cnt[k] / (float) nangs);
              /* Add to "segment" mean */
              avg_seg_cnt[j] += avg_Z_cnt[k];
              /* "Fix" norm for all angles */
              for (l = 0; l < nangs; l++) {
                /* Calculate current "theta" norm...  */
                if (avg_Z_cnt[k] > 0.0) {
                  avg_theta_cnt[l] = (avg_theta_cnt[l] / avg_Z_cnt[k]);
                } else {
                  avg_theta_cnt[l] = 0.0;
                }
                /* Get pointer to current position */
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                /* Set current theta norms... */
                for (ii = 0; ii < nprojs; ii++) {
                  *ftmp_ptr = (*ftmp_ptr * avg_theta_cnt[l]);
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                  //if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 1.0;
                  ftmp_ptr++;
                }
              }
            }
            /* Calculate current "segment" mean and set norm */
            avg_seg_cnt[j] = (avg_seg_cnt[j] / (float) cur_Z);
            /* Add to current "sino" mean */
            savg += avg_seg_cnt[j];
            /* "Fix" norm for all planes... */
            for (k = 0; k < cur_Z; k++) {
              /* Calculate current "plane" norm */
              if (avg_seg_cnt[j] > 0.0) {
                avg_Z_cnt[k] = (avg_Z_cnt[k] / avg_seg_cnt[j]);
              } else {
                avg_Z_cnt[k] = 0.0;
              }
              /* Get pointer to current position */
              ftmp_ptr = &fsino[(i * tot_sino_size) + 
                              ((off_Z + k) * sino_size)];
              /* Set current sinogram norms... */
              for (l = 0; l < sino_size; l++) {
                *ftmp_ptr = (*ftmp_ptr * avg_Z_cnt[k]);
                if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                //if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 1.0;
                ftmp_ptr++;
              }
            }
            /* Get "new" offset */
            off_Z += cur_Z;
          }
          /* Calculate current "sinogram" mean and set norm */
          savg = (savg / (float) nSegs);
          /* Zero offset */
          off_Z = 0;
          /* "Fix" norm for all segments */
          for (j = 0; j < nSegs; j++) {
            cur_Axis = (j + 1) / 2;     /* Get current axis */
            /* Get # of planes in current segment */
            if (j == 0) cur_Z = _max_Z;
            else cur_Z = z_elems[cur_Axis];
            /* Calculate current "segment" norm */
            if (savg > 0.0) {
              avg_seg_cnt[j] = (avg_seg_cnt[j] / savg);
            } else {
              avg_seg_cnt[j] = 0.0;
            }
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                              (off_Z * sino_size)];
            /* Set current segment norms... */
            for (k = 0; k < (cur_Z * sino_size); k++) {
              *ftmp_ptr = (*ftmp_ptr * avg_seg_cnt[j]);
              if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
              //if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 1.0;
              ftmp_ptr++;
            }
            /* Get "new" offset */
            off_Z += cur_Z;
          }
        }
        /* "Norm" counts have been calculated and set, now
           calculate the "true" normalization values */
        for (i = 0; i < num_sinos; i++) {
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (*ftmp_ptr > MIN_NORM) *ftmp_ptr = (1.0F / *ftmp_ptr);
            else *ftmp_ptr = _out_of_bounds_norm;
            /* if (*ftmp_ptr > MIN_NORM) *ftmp_ptr = (1.0F / *ftmp_ptr); */
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                          smin, smax, scnts, savg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        } 
      } else {      /* Norm as "component"-based */
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, "Generating point source component normalization.\n");
          fprintf(_log_ptr, "Calculating crystal interference correction.\n");
        }
        fprintf(stdout, "Generating point source component normalization.\n");
        fprintf(stdout, "Calculating crystal interference correction.\n");
        /* calculate the crystal interference pattern and average */
        for (i = 0; i < num_sinos; i++) {
          tmp_ptr = &sino[i * tot_sino_size];   /* Set pointers to sinos */
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < _tot_Z; j++) {
            scnts_tmp = 0.0;
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              for (l = 0; l < nprojs; l++) {
                blk_hist[cur_view + l] += *tmp_ptr;
                blk_avg[l] += *tmp_ptr;
                rtmp = (float) *tmp_ptr * pl_src[l];
                *ftmp_ptr = rtmp;
                tmp_ptr++;
                ftmp_ptr++;
              }
            }
          }
        }
        /* Get crystal interference pattern */
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            if (blk_avg[j] > 0) {
              rtmp = (float) blk_hist[cur_view + j] / (float) blk_avg[j]; 
            } else {
              rtmp = 0.0; 
            }
            crys_inter[cur_view + j] = rtmp;
          }
        }
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter[i] *= (float) _trans_crys_per_blk;
        }
        /* Calculate correction for geometry */
        sprintf(ErrBuf, "Calculating geometric correction.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            rtmp = (float) blk_hist[cur_view + j] * crys_inter[cur_view + j];
            crys_avg[j] += (rtmp * pl_src[j]);
          }
        }
        /* Apply correction for geometry to crystal interference pattern */
        smin = LARGEF;              /* Reset all min, max, etc. */
        smax = NLARGEF;
        savg = 0.0;
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            rtmp = crys_avg[j] * crys_inter[cur_view + j];
            if (rtmp <= 0.0) rtmp = 0.0;
            if (rtmp < smin) smin = rtmp;
            if (rtmp > smax) smax = rtmp;
            savg += rtmp;
            crys_inter[cur_view + j] = rtmp;
          }
        }
        savg = (savg / (float) study_inter_cnt);    /* Calc average */
        /* Scale crystal interfence pattern based on average */
        if (savg > 0.0) {
          for (i = 0; i < study_inter_cnt; i++) {
            crys_inter[i] = (crys_inter[i] / savg);
          } 
        }
      
        /* Output crystal interference pattern, if needed */
        if (_crys_ptr != NULL) {
          sprintf(ErrBuf, "Writing crystal interference data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                           study_inter_cnt, _crys_ptr);
          if (rtn_cnt != study_inter_cnt) {
            sprintf(ErrBuf, "Error writing crystal interference file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          } 
        }
   
        /* Now calculate the normalization for current span/ring difference */
        sprintf(ErrBuf, "Generating normalization from components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Check for an "input" sinogram */
        if (_norm_sino_in) {
          /* Clear the sinograms */
          for (i = 0; i < num_sinos; i++) {   
            ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
            for (j = 0; j < _tot_Z; j++) {
              fzero(ftmp_ptr, sino_size);
              ftmp_ptr += sino_size;
            }
          }
        }
        /* Fill in the axial offset arrays */
        ftmp_ptr = fsino;
        rtmp = (float) eff_tot / (float) (_axial_crys * _crys_per_ring);
        rtmp = (rtmp * rtmp);
        if (rtmp <= 0.0) {
          sprintf(ErrBuf, "Error with crystal efficiencies.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
    
        /* Get the axial offset */
        for (ay = 0; ay < _axial_crys; ay++) {
          for (by = 0; by < _axial_crys; by++) {
            ssrb_pl = ay + by;                  /* Get SSRB plane value */    
            if (_bin_type == SSRB) {
              if (_span == 1) ssrb_pl /= 2;     /* Check for directs only */
              del_off = ay - by;                /* Get ring diff */
              if (del_off < 0) del_off *= -1;   /* Absolutely */ 
              if (del_off <= _max_rd) {
                itmp = ssrb_pl * sino_size;     /* Set sinogram offset (plane) */ 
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
                del_off = ssrb_pl - ((_max_Z - z_elems[del_axis]) / 2);
                if (cur_axis < 0) {
                  /* Set sinogram offset for negative axis */
                  itmp = del_off + del_z[del_axis] + z_elems[del_axis];
                } else {
                  /* Set sinogram offset */
                  itmp = del_off + del_z[del_axis];
                }
                itmp *= sino_size;  /*  include sino size */ 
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
                  itmp = del_off + del_z[del_axis] + z_elems[del_axis];
                } else {
                  /* Set sinogram offset */
                  itmp = del_off + del_z[del_axis];
                }
                itmp *= sino_size;  /*  include sino size */ 
              } 
            }
            
            /* Get the transaxial offset */
            itmpB = ((_crys_per_ring * 3) / 4);            /* Get starting crystals */
            /* "Fix" the intrinsic rotation due to block positioning */
            itmpB += _intrinsic_crystal_offset; 
            if (itmpB >= _crys_per_ring) itmpB -= _crys_per_ring;
            if (itmpB < 0) itmpB += _crys_per_ring;         /*   or the "other" way */
            itmpA = itmpB + 1;
            for (i = 0; i < nangs; i++) {
              ax = itmpA;                              /* Get starting crystals */
              bx = itmpB;
              for (j = 0; j < _crys_per_ring - 1; j++) {
                if (ax >= _crys_per_ring) ax -= _crys_per_ring; /* Get "correct" crystal */
                if (ax < 0) ax += _crys_per_ring;               /* Get "correct" crystal */
                if (bx >= _crys_per_ring) bx -= _crys_per_ring; /* Get "correct" crystal */
                if (bx < 0) bx += _crys_per_ring;               /* Get "correct" crystal */
    
                /* fprintf(stdout, "%d %d %d %d\n", j, i, ax, bx); */
    
                /* Do ONLY the selected range of projection elements */
                if ((j >= (del_trim - 1)) && (j < (_crys_per_ring - del_trim - 1))) {
                  cur_pr = j - del_trim + 1;
                  /*
                  fprintf(stdout, " Angle: %d  proj: %d  ax: %d  bx: %d.\n", 
                                  i, cur_pr, ax, bx);
                  */
                  /* Add norm value to others */
                  ftmp_ptr[itmp + (i * nprojs) + cur_pr] += 
                              ((float) (crys_hist[ax] * crys_hist[bx]) / 
                               rtmp);
                }
                if (((j / 2) * 2) == j) {
                  ax++;
                } else {
                  bx--;
                }
    
              }
              /* Increment crystal values for next angle */
              itmpA++;
              itmpB++;
            }
          }
        }
        /* Check for output of detector efficiency norm into file */
        if (_debug & DEBUG_COMP_NORM) {
          if (_local) strcpy(str0, _ldrive);
          else strcpy(str0, _rdrive);
          strcat(str0, _test_dir);
          strcat(str0, det_norm_file);
          sprintf(ErrBuf, "Opening detector eff norm file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          /* Open the file by just doing a write with "w+b" */
          fptr = fopen(str0, "wb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening detector eff norm file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE); 
          }
          /* Output each detector efficiency sinogram */
          for (i = 0; i < num_sinos; i++) {   
            ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
            for (j = 0; j < _tot_Z; j++) {
              rtn_cnt = fwrite(ftmp_ptr, sizeof(float), sino_size, fptr);
              if (rtn_cnt != sino_size) {       /* A "real" problem now */
                sprintf(ErrBuf, "Error writing detector eff norm file - %s.", str0);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
                fclose(fptr);
                return(FAILURE); 
              }
              ftmp_ptr += sino_size;
            }
          }
          fclose(fptr);  
        }
        /* Now "correct" for geometry and compute actual norm */
        for (i = 0; i < num_sinos; i++) {
          smin = LARGEF;              /* Reset all min, max, etc. */
          smax = NLARGEF;
          scnts = 0.0;
          savg = 0.0;   
          ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
          for (j = 0; j < _tot_Z; j++) {
            scnts_tmp = 0.0;
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              for (l = 0; l < nprojs; l++) {
                rtmp = crys_inter[cur_view + l] * (*ftmp_ptr);
                if (rtmp <= 0.0) rtmp = 0.0;
                if (rtmp < smin) smin = rtmp;
                if (rtmp > smax) smax = rtmp;
                scnts_tmp += rtmp;
                *ftmp_ptr = rtmp;
                ftmp_ptr++;
              }
            }
            savg += (scnts_tmp / (float) sino_size);
            scnts += scnts_tmp;
          }
          /* The data has been converted and min/max/total found. 
             Now do the average and compute norm */
          /* savg = scnts / (float) (tot_sino_size); */
          savg = (savg / (float) _tot_Z);
          if (savg <= 0.0) savg = 1.0;
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (savg > 0.0) {
              rtmp = (*ftmp_ptr / savg);
            } else {
              rtmp = 0.0;
            }
            if (rtmp > 0.01) *ftmp_ptr = rtmp;
            else *ftmp_ptr = 0.0;
            //if (rtmp > MIN_NORM) *ftmp_ptr = (savg / *ftmp_ptr);
            //else *ftmp_ptr = 1.0;
            ftmp_ptr++;
          }
          /* Recompute average */
          savg = 0.0;   
          ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
          for (j = 0; j < _tot_Z; j++) {
            scnts_tmp = 0.0;
            for (k = 0; k < sino_size; k++) {
              rtmp = *ftmp_ptr;
              scnts_tmp += rtmp;
              ftmp_ptr++;
            }
            savg += (scnts_tmp / (float) sino_size);
          }
          /* Now do the average and compute norm */
          /* savg = scnts / (float) (tot_sino_size); */
          savg = (savg / (float) _tot_Z);
          if (savg <= 0.0) savg = 1.0F;
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (savg > 0.0) {
              rtmp = (*ftmp_ptr / savg);
            } else {
              rtmp = 0.0F;
            }
            if (rtmp > MIN_NORM) *ftmp_ptr = 1.0F / rtmp;
            else *ftmp_ptr = _out_of_bounds_norm;
            //if (rtmp > MIN_NORM) *ftmp_ptr = (savg / *ftmp_ptr);
            //else *ftmp_ptr = 1.0F;
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                          smin, smax, scnts, savg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        } 
      } 
    }
    if (_pblank_info != NULL) {
      sprintf(ErrBuf, "Writing blank sinogram and normalization.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf); 
    } else {
      sprintf(ErrBuf, "Writing normalization.");  
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);  
    }
    /* Check for input Blank sinogram for generating norm */
    if (_norm_sino_in) {
      /* Copy current input Blank subheader to norm subheader */
      ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, psub_hdr);
      if (ErrStr != NULL) {
        sprintf(ErrBuf, "Error copying Blank subheader to norm subheader.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);
      }
      /* Data file pointer */
      Update_Data_Pointer(pnorm_info);
    } else {
      /* Set subheader to current values */
      /* Data file pointer */
      Update_Data_Pointer(pnorm_info);
      /* Frame start time (start of study = 0) */
      psub_hdr->frame_start = (float) _frame_time / _time_ticks;            
      /*   and time in "frame", both in secs */
      //psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      // DFN 07/29/04 Corrected factor for gating time, yet again
      // DFN 07/19/04 Corrected factor for gating time
      //psub_hdr->frame_duration = (float) _hist_time / _time_ticks;
      // DFN 06/11/03 Added correct support for gating time
      psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      if (_use_gating) {
        if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
        else gating_factor = 1.0F;
      } else {  
        // DFN 07/29/04 Adjust factor for "true" histogramming time
        if (_hist_time > 0) {
          gating_factor = ((float) _cur_time / (float) _hist_time);
        } else {
          gating_factor = 1.0F;
        }
      }
      // DFN 06/11/03 Added correct support for gating time 
      /*
      if (_use_gating) {
        psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      } else {
        psub_hdr->frame_duration = (float) _hist_time / _time_ticks;
      }
      */
      /* Store "current" absolute bed position */
      psub_hdr->bed_offset = _horiz_bed_pos;
      psub_hdr->end_bed_offset = _horiz_bed_pos;      /* Static bed position */
      psub_hdr->vertical_bed_offset = _vert_bed_pos;
      /* Store prompts, delays, and trues counters */
      psub_hdr->prompts = _prompt_counter;
      psub_hdr->delays = _delay_counter;
      psub_hdr->trues = _true_counter;
      /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
      psub_hdr->unhist_prompts = _unhist_prompt_counter;
      psub_hdr->unhist_delays = _unhist_delay_counter;
      psub_hdr->unhist_trues = _unhist_true_counter;
      /* Check prompts "total" */
      if ((_prompt_counter + _unhist_prompt_counter) > _prompt_counts_total) {
        _prompt_counts_total = (_prompt_counter + _unhist_prompt_counter);
      }
      psub_hdr->raw_prompts = _prompt_counts_total;
      /* Make sure that the CC delays are >= total */
      if ((_delay_counter + _unhist_delay_counter) > _delay_counts_total) {
        _delay_counts_total = (_delay_counter + _unhist_delay_counter);
      }
      psub_hdr->raw_delays = _delay_counts_total;
      psub_hdr->raw_trues = _prompt_counts_total - _delay_counts_total;
      /* DFN 05/13/03 Added support for prompt/delay rates */
      psub_hdr->prompts_rate = _prompt_rate;
      psub_hdr->delays_rate = _delay_rate;
      /* Check and calculate decay factor */       
      if (_lambda != 0.0) {
        /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
        rtmp = _lambda * psub_hdr->frame_duration;
        if (rtmp == 0.0F) {
          sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                       (1.0F - (float) exp(-rtmp));
        psub_hdr->decay_correction = decay_factor;
      } else {
        decay_factor = 1.0F;
        psub_hdr->decay_correction = 1.0F;
      }
      /* Check for singles being present */
      if (_singles_present) {
        /* Set number of singles rates in array */
        pmain_hdr->number_of_singles = _tot_blks;
        psub_hdr->number_of_singles = _tot_blks;
        /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
        /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
        //if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA */
        //  rtmp = _lambda * psub_hdr->frame_duration;
        //  if (rtmp == 0.0F) rtmp = 1.0F;
        //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
        //} else {
        //  rtmp = 1.0F;
        //}
        /* Store "mean" value for each block and clear them */
        for (i = 0; i < _tot_blks; i++) {
          if (singles_samples[i] > 0) {
            psub_hdr->singles[i] = (singles[i]) / 
                                   (float) singles_samples[i];
          } else {
            psub_hdr->singles[i] = 0.0;
          }
          /* Do the "raw" singles as well */
          if (raw_singles_samples[i] > 0) {
            psub_hdr->raw_singles[i] = (raw_singles[i]) / 
                                       (float) raw_singles_samples[i];
          } else {
            psub_hdr->raw_singles[i] = 0.0;
          }
        }
      } else {
        /* Set number of singles rates in array to "0" */
        pmain_hdr->number_of_singles = 0;
        psub_hdr->number_of_singles = 0;
      }
      /* Get the scale factor - list mode SHOULD NOT have a scale factor */
      psub_hdr->scale_factor = 1.0;
      // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
      psub_hdr->scale_factor *= (decay_factor * gating_factor);
    }
    /* Update "blank" headers, if needed */
    if (_pblank_info != NULL) {
      /* Check for input Blank sinogram for norm */
      if (_norm_sino_in) {
        /* Copy current input Blank subheader to "remapped" blank subheader */
        ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, &_pblank_info->sub_hdr);
        if (ErrStr != NULL) {
          sprintf(ErrBuf, "Error copying Blank subheader to norm subheader.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        /* Data file pointer */
        Update_Data_Pointer(_pblank_info);
        /* Get the scale factor - list mode SHOULD NOT have a scale factor */
        //_pblank_info->sub_hdr.scale_factor = 1.0;
      } else {
        /* Data file pointer */
        Update_Data_Pointer(_pblank_info);
        /* Frame start time (start of study = 0) */
        _pblank_info->sub_hdr.frame_start = (float) _frame_time / _time_ticks;            
        /*   and time in "frame", both in secs */
        //_pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        // DFN 07/29/04 Corrected factor for gating time, yet again
        // DFN 07/19/04 Corrected factor for gating time
        //_pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
        // DFN 06/11/03 Added correct support for gating time
        _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        if (_use_gating) {
          if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
          else gating_factor = 1.0F;
        } else {  
          // DFN 07/29/04 Adjust factor for "true" histogramming time
          if (_hist_time > 0) {
            gating_factor = ((float) _cur_time / (float) _hist_time);
          } else {
            gating_factor = 1.0F;
          }
        }
        // DFN 06/11/03 Added correct support for gating time 
        /*
        if (_use_gating) {
          _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        } else {
          _pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
        }
        */
        /* Store "current" absolute bed position */
        _pblank_info->sub_hdr.bed_offset = _horiz_bed_pos;
        _pblank_info->sub_hdr.end_bed_offset = _horiz_bed_pos;    /* Static bed position */
        _pblank_info->sub_hdr.vertical_bed_offset = _vert_bed_pos;
        /* Store prompts, delays, and trues counters */
        _pblank_info->sub_hdr.prompts = _prompt_counter;
        _pblank_info->sub_hdr.delays = _delay_counter;
        _pblank_info->sub_hdr.trues = _true_counter;
        /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
        _pblank_info->sub_hdr.unhist_prompts = _unhist_prompt_counter;
        _pblank_info->sub_hdr.unhist_delays = _unhist_delay_counter;
        _pblank_info->sub_hdr.unhist_trues = _unhist_true_counter;
        _pblank_info->sub_hdr.raw_prompts = _prompt_counts_total;
        _pblank_info->sub_hdr.raw_delays = _delay_counts_total;
        _pblank_info->sub_hdr.raw_trues = _prompt_counts_total - _delay_counts_total;
        /* DFN 05/13/03 Added support for prompt/delay rates */
        _pblank_info->sub_hdr.prompts_rate = _prompt_rate;
        _pblank_info->sub_hdr.delays_rate = _delay_rate;
        /* Get the scale factor - list mode SHOULD NOT have a scale factor */
        _pblank_info->sub_hdr.scale_factor = 1.0;
        /* Check and calculate decay factor */       
        if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
          rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
          if (rtmp == 0.0F) {
            sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
          decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                         (1.0F - (float) exp(-rtmp));
          _pblank_info->sub_hdr.decay_correction = decay_factor;
        } else {
           decay_factor = 1.0F;
          _pblank_info->sub_hdr.decay_correction = 1.0F;
        }
        // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
        _pblank_info->sub_hdr.scale_factor *= ((decay_factor * gating_factor) / _randoms_scale_factor);
        /* Check for singles being present */
        if (_singles_present) {
          /* Set number of singles rates in array */
          _pblank_info->main_hdr.number_of_singles = _tot_blks;
          _pblank_info->sub_hdr.number_of_singles = _tot_blks;
          /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
          /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
          //if (_lambda != 0.0) {
            /* This is the "counts average" approach, based on NEMA */
          //  rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
          //  if (rtmp == 0.0F) rtmp = 1.0F;
          //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
          //} else {
          //  rtmp = 1.0F;
          //}
          /* Store "mean" value for each block and clear them */
          for (i = 0; i < _tot_blks; i++) {
            if (singles_samples[i] > 0) {
              _pblank_info->sub_hdr.singles[i] = (singles[i]) / 
                                                 (float) singles_samples[i];
            } else {
              _pblank_info->sub_hdr.singles[i] = 0.0;
            }
            /* Do the "raw" singles as well */
            if (raw_singles_samples[i] > 0) {
              psub_hdr->raw_singles[i] = (raw_singles[i]) / 
                                         (float) raw_singles_samples[i];
            } else {
              psub_hdr->raw_singles[i] = 0.0;
            }
          }
          /* Check for deadtime correction - singles SHOULD be available */
          /* Check for global estimate */
          if (_deadtime_type == GlobalSinglesEst) {
            /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
            /* Compute deadtime correction using non-paralyzable model */
            _pblank_info->sub_hdr.deadtime_correction = 
                        Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
            /* Deadtime correction should always be >= 1.0F */
            if (_pblank_info->sub_hdr.deadtime_correction < 1.0F) 
                                      _pblank_info->sub_hdr.deadtime_correction = 1.0;
            /* Put deadtime correction into current scale factor */
            _pblank_info->sub_hdr.scale_factor *= _pblank_info->sub_hdr.deadtime_correction;
          }
        } else {
          /* Set number of singles rates in array to "0" */
          _pblank_info->main_hdr.number_of_singles = 0;
          _pblank_info->sub_hdr.number_of_singles = 0;
        }
      }
      /* Data file pointer */
      Update_Data_Pointer(_pblank_info);
      /* Frame start time (start of study = 0) */
      _pblank_info->sub_hdr.frame_start = (float) _frame_time / _time_ticks;            
      /*   and time in "frame", both in secs */
      //_pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
      // DFN 07/29/04 Corrected factor for gating time, yet again
      // DFN 07/19/04 Corrected factor for gating time
      //_pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
      // DFN 06/11/03 Added correct support for gating time
      _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
      if (_use_gating) {
        if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
        else gating_factor = 1.0F;
      } else {  
        // DFN 07/29/04 Adjust factor for "true" histogramming time
        if (_hist_time > 0) {
          gating_factor = ((float) _cur_time / (float) _hist_time);
        } else {
          gating_factor = 1.0F;
        }
      }
      // DFN 06/11/03 Added correct support for gating time 
      /*
      if (_use_gating) {
        _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
      } else {
        _pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
      }
      */
      /* Store "current" absolute bed position */
      _pblank_info->sub_hdr.bed_offset = _horiz_bed_pos;
      _pblank_info->sub_hdr.end_bed_offset = _horiz_bed_pos;    /* Static bed position */
      _pblank_info->sub_hdr.vertical_bed_offset = _vert_bed_pos;
      /* Store prompts, delays, and trues counters */
      _pblank_info->sub_hdr.prompts = _prompt_counter;
      _pblank_info->sub_hdr.delays = _delay_counter;
      _pblank_info->sub_hdr.trues = _true_counter;
      /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
      _pblank_info->sub_hdr.unhist_prompts = _unhist_prompt_counter;
      _pblank_info->sub_hdr.unhist_delays = _unhist_delay_counter;
      _pblank_info->sub_hdr.unhist_trues = _unhist_true_counter;
      _pblank_info->sub_hdr.raw_prompts = _prompt_counts_total;
      _pblank_info->sub_hdr.raw_delays = _delay_counts_total;
      _pblank_info->sub_hdr.raw_trues = _prompt_counts_total - _delay_counts_total;
      /* DFN 05/13/03 Added support for prompt/delay rates */
      _pblank_info->sub_hdr.prompts_rate = _prompt_rate;
      _pblank_info->sub_hdr.delays_rate = _delay_rate;
      /* Check and calculate decay factor */       
      if (_lambda != 0.0) {
        /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
        rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
        if (rtmp == 0.0F) {
          sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                       (1.0F - (float) exp(-rtmp));
        _pblank_info->sub_hdr.decay_correction = decay_factor;
      } else {
         decay_factor = 1.0F;
        _pblank_info->sub_hdr.decay_correction = 1.0F;
      }
      /* Get the scale factor - list mode SHOULD NOT have a scale factor */
      _pblank_info->sub_hdr.scale_factor = 1.0;
      // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
      _pblank_info->sub_hdr.scale_factor *= ((decay_factor * gating_factor) / _randoms_scale_factor);
      /* Check for singles being present */
      if (_singles_present) {
        /* Set number of singles rates in array */
        _pblank_info->main_hdr.number_of_singles = _tot_blks;
        _pblank_info->sub_hdr.number_of_singles = _tot_blks;
        /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
        /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
        //if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA */
        //  rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
        //  if (rtmp == 0.0F) rtmp = 1.0F;
        //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
        //} else {
        //  rtmp = 1.0F;
        //}
        /* Store "mean" value for each block and clear them */
        for (i = 0; i < _tot_blks; i++) {
          if (singles_samples[i] > 0) {
            _pblank_info->sub_hdr.singles[i] = (singles[i]) / 
                                               (float) singles_samples[i];
          } else {
            _pblank_info->sub_hdr.singles[i] = 0.0;
          }
          /* Do the "raw" singles as well */
          if (raw_singles_samples[i] > 0) {
            psub_hdr->raw_singles[i] = (raw_singles[i]) / 
                                       (float) raw_singles_samples[i];
          } else {
            psub_hdr->raw_singles[i] = 0.0;
          }
        }
        /* Check for deadtime correction - singles SHOULD be available */
        /* Check for global estimate */
        if (_deadtime_type == GlobalSinglesEst) {
          /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
          /* Compute deadtime correction using non-paralyzable model */
          _pblank_info->sub_hdr.deadtime_correction = 
                    Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
          /* Deadtime correction should always be >= 1.0F */
          if (_pblank_info->sub_hdr.deadtime_correction < 1.0F) 
                                    _pblank_info->sub_hdr.deadtime_correction = 1.0;
          /* Put deadtime correction into current scale factor */
          _pblank_info->sub_hdr.scale_factor *= _pblank_info->sub_hdr.deadtime_correction;
        }
      } else {
        /* Set number of singles rates in array to "0" */
        _pblank_info->main_hdr.number_of_singles = 0;
        _pblank_info->sub_hdr.number_of_singles = 0;
      }
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      for (j = 0; j < num_sinos; j++) {
        lmin = MAX_POS_INT32;                /* Minimum value in blank frame */
        lmax = MAX_NEG_INT32;                /* Maximum value in blank frame */
        blmin = LARGEF;                      /* Minimum value in blank frame */
        blmax = NLARGEF;                     /* Maximum value in blank frame */
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        for (k = 0; k < _tot_Z; k++) {
          /* Output each blank sinogram, if needed */
          if (_pblank_info != NULL) {
            /* Get pointer to current sinogram */
            tmp_ptr = &sino[((((i * num_sinos) + j) * _tot_Z) + k) * 
                               sino_size];
            /* Check for remapping */
            if (_remap) {
              remap_sinogram((char *) tmp_ptr, PROC_INT);
              ftmp_ptr = _remap_fsino;
              /* Check for min and max in this plane */
              for (l = 0; l < out_sino_size; l++) {
                if (ftmp_ptr[l] < blmin) blmin = ftmp_ptr[l];     /* Minimum? */
                if (ftmp_ptr[l] > blmax) blmax = ftmp_ptr[l];     /* Maximum? */
              }
              /* Output each blank sinogram */
              ErrStr = Data_Write(_pblank_info, (char *) ftmp_ptr, 
                                  PROC_FLOAT, (unsigned int) out_sino_size);
            } else {
              /* Check for min and max in this plane */
              for (l = 0; l < out_sino_size; l++) {
                if (tmp_ptr[l] < lmin) lmin = tmp_ptr[l];     /* Minimum? */
                if (tmp_ptr[l] > lmax) lmax = tmp_ptr[l];     /* Maximum? */
              }
              /* Output each blank sinogram */
              ErrStr = Data_Write(_pblank_info, (char *) tmp_ptr, 
                                  PROC_INT, (unsigned int) out_sino_size);
            }
            /* Check for errors */        
            if (ErrStr != NULL) {
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
              fprintf(stderr, "%s\n", ErrStr);
              return(FAILURE);
            }
          }
          /* Get pointer to current sinogram */
          ftmp_ptr = &fsino[((((i * num_sinos) + j) * _tot_Z) + k) * 
                             sino_size];
          /* Check for remapping */
          if (_remap) {
            remap_sinogram((char *) ftmp_ptr, PROC_FLOAT);
            ftmp_ptr = _remap_fsino;
          }
          /* Check for min and max in this plane */
          for (l = 0; l < out_sino_size; l++) {
            if (ftmp_ptr[l] < frmin) frmin = ftmp_ptr[l];     /* Minimum? */
            if (ftmp_ptr[l] > frmax) frmax = ftmp_ptr[l];     /* Maximum? */
          }
          /* Output each "float" sinogram */
          ErrStr = Data_Write(pnorm_info, (char *) ftmp_ptr, 
                              PROC_FLOAT, (unsigned int) out_sino_size);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          }
        }
        /* "frame" done, so update "header" for blank, if needed */
        if (_pblank_info != NULL) {
          /* Check for remapping */
          if (_remap) {
            _pblank_info->sub_hdr.minimum = blmin / _randoms_scale_factor;           /* Minimum value in frame */
            _pblank_info->sub_hdr.maximum = blmax / _randoms_scale_factor;           /* Maximum value in frame */
          } else {
            _pblank_info->sub_hdr.minimum = (float) lmin / _randoms_scale_factor;     /* Minimum value in frame */
            _pblank_info->sub_hdr.maximum = (float) lmax / _randoms_scale_factor;     /* Maximum value in frame */
          }
          /* Check for input Blank sinogram... */
          if (_norm_sino_in) {
            ErrStr = Frame_End(_pblank_info, 
                               _input_frame, _input_event, _input_gate, _input_bed);
          } else {
            // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
            /* "frame" done, so update "header" */
            ErrStr = Frame_End(_pblank_info, 
                               _frame_count, local_events[j], _output_gating_bin, _bed);
          }
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          } 
        }
        psub_hdr->minimum = frmin;             /* Minimum value in frame */
        psub_hdr->maximum = frmax;             /* Maximum value in frame */
        /* "frame" done, so update "header" for normalization */
        /*   Check for input Blank sinogram... */
        if (_norm_sino_in) {
          ErrStr = Frame_End(pnorm_info, 
                             _input_frame, _input_event, _input_gate, _input_bed);
        } else {
          // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
          /* "frame" done, so update "header" */
          ErrStr = Frame_End(pnorm_info, 
                             _frame_count, local_events[j], _output_gating_bin, _bed);
        }
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }

    
    /* Get time for writing normalization */
    time(&t1);
    del_t = difftime(t1, t0);
    //fprintf(stdout, " Normalization writing time: %f secs.\n", del_t);
    
    return(SUCCESS);
}


/* output_norm_inv

      This subroutine does the actually histogramming based on 
    parameters setup within the main routine. Both SSRB and 
    full 3D histogramming are supported. 

*/

int output_norm_inv(pHist_Data phist_data, pData_Info pnorm_info)
{
    short int otemp[MAXTEMP];
    int i, j, k, l, ii, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size, out_sino_size;
    int cur_Z, cur_Axis, nSegs, off_Z, nprojs_d2, nprojs_d8;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, ax, ay, bx, by, cur_pr, avg_cnt, below_avg, at_avg, above_avg;
    int del_off, ssrb_pl, del_axis, cur_axis, del_rc;
    int tot_crys, study_inter_cnt, itmpA, itmpB;
    int cur_view, local_events[2], hist_avg[1000];
    
    int num_sinos, tot_sinos, tot_sino_size, lmin, lmax;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, rtn_cnt, eff_tot;
    
    int *crys_hist=NULL, *ltmp_ptr=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *sino=NULL, *cur_sino=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    
    float pl_src[MAXPROJS], f1[MAXTEMP], f2[MAXTEMP];
    float rtmp, smin, smax, scnts, scnts_tmp, savg, frmin, frmax, c_o_m;
    float blmin, blmax, frscale, decay_factor, gating_factor;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    
    double del_t;
    time_t t0, t1;
    
    char str0[STRLEN], ErrBuf[STRLEN], *ErrStr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    
    FILE *fptr;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &pnorm_info->main_hdr;
    psub_hdr = &pnorm_info->sub_hdr;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                    /* Get # of projection elements */
    nprojs_d2 = nprojs / 2;                 /*    and 1/2 of projections */
    nprojs_d8 = nprojs / 8;                 /*    and 1/8 of projections */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                    /*   and # of transaxial angles */
    sino_size = nangs * nprojs;             /*   sinogram size */
    /* Check for remapping */
    if (_remap)  out_sino_size = _remap_sino_size;
    else out_sino_size = sino_size;
    
    sprintf(ErrBuf, "Nprojs: %d  nangs: %d   sino_size: %d.", 
            nprojs, nangs, sino_size);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    
    /* Set local pointers to pointers inside the histogram data 
       structure. This simplies the conversion of this code */
    /* Pointers for Z elements information */
    z_elems = phist_data->z_elems;     /* Number of Z elements per segment */
    del_z = phist_data->del_z;       /* Total of Z elements UP TO segment */
    /* Pointers for crystal and block histograms - normalization stuff
       in particular, the component-based normalization */
    crys_hist = phist_data->crys_hist;   /* Crystal histogram array */
    blk_hist = phist_data->blk_hist;    /* Block histogram array */
    blk_avg = phist_data->blk_avg;     /* "Average" of block histogram array */
    crys_inter = phist_data->crys_inter;  /* Crystal interference array */
    crys_avg = phist_data->crys_avg;    /* "Average" of crystal interference */
    bucket_hist = phist_data->bucket_hist;   /* TX bucket histogram array */
    geom_profile = phist_data->geom_profile;    /* Geometric profile */
    /* Pointers for the "mean" counts for normalization */
    avg_theta_cnt = phist_data->avg_theta_cnt; /* "Average" counts in each theta */
    avg_Z_cnt = phist_data->avg_Z_cnt;     /* "Average" counts in each plane */
    avg_seg_cnt = phist_data->avg_seg_cnt; /* "Average" counts in each segment */
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    r_offset = phist_data->r_offset;    /* Radial offset */
    theta_offset = phist_data->theta_offset;/* Angular offset */
    rt_offset = phist_data->rt_offset;   /* "Both" radial and angular offset */
    sino_offset = phist_data->sino_offset; /* Sinogram offset */
    /* Pointers for singles rates and number of samples */
    ptsrc_corr = phist_data->ptsrc_corr;      /* Point source correction array */
    singles_samples = phist_data->singles_samples; /* Number of singles samples */
    singles = phist_data->singles;         /* Total singles per block */
    raw_singles_samples = phist_data->raw_singles_samples; /* Number of "raw" singles samples */
    raw_singles = phist_data->raw_singles;         /* Total "raw" singles per block */
    deadtime_delays = phist_data->deadtime_delays;  /* Deadtime delays */
    /* Pointers for actual histogramming arrays */
    sino = phist_data->sino;        /* Integer histogram (sinograms) */
    fsino = phist_data->fsino;       /* Float sinograms */
    blank = phist_data->blank;       /* Float blank sinogram */
    attn = phist_data->attn;        /* Float attenuation correction */
    
    /* Get number of "segments" */
    nSegs = (2 * _nAxes) - 1;
    
    /* Setup size info */
    tot_sino_size = _tot_Z * sino_size;
    /* Setup offset for delays, if needed */
    switch (_delays_usage) {
      case NO_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* No offset for delay sino volume */
        local_events[0] = PROMPTS;      /* Setup "event types" */
        local_events[1] = PROMPTS;      /*   "really" not used */
        break;
      case SUBTRACT_DELAYS:
      case SUBTRACT_GENERATED_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* Offset to "trues" (p-d) sino vol */
        local_events[0] = TRUES;        /* Setup "event types" */
        local_events[1] = TRUES;      /*   "really" not used */
        break;
      case SEPARATE_DELAYS:
      case SEPARATE_GENERATED_DELAYS:
      default:
        num_sinos = 2;                  /* "2" sino volumes */
        delay_offset = tot_sino_size;   /* Offset to delays sino volume */
        local_events[0] = PROMPTS;      /* Setup "event types" */
        local_events[1] = DELAYS;
        break;
    }
    /* Always do prompts and delays separate, regardless of "delays_usage" */
    if ((_output_mode != NormData) && !_limited_memory) {
      num_sinos = 2;                    /* "2" sino volumes */
      delay_offset = tot_sino_size;     /* Offset to delays sino volume */
    }
    /* Check to see if it's "singles" */
    if (_acq_mode == ACQ_SINGLES) {
      local_events[0] = SINGLES;        /* Setup "event types" */
      local_events[1] = SINGLES;        /*   "really" not used */    
      /* If singles, ONLY "prompts" are needed */
      num_sinos = 1;                  /* Only "1" sino volume */
      delay_offset = 0;               /* No offset for delay sino volume */
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //tot_sinos = _gating_bins * num_sinos;     /* Get "total" sinos in ALL gates */
    tot_sinos = num_sinos;     /* Get "total" sinos in SINGLE gates */
    
    /* Count for crystal interference arrays */
    study_inter_cnt = nprojs * _trans_crys_per_blk;
    
    /* Calculate count for transaxial pointer offset arrays */
    itmp = 2;
    crys_shft = 1;
    while (itmp < _crys_per_ring)  {
      itmp *= 2;      /* Get pwr of 2 crystal number */
      crys_shft++;     /*   and get number of shifts */
    }
    crys_pwr2 = itmp;                        /* Save the "offset" */
    crys_pwr2_sq = crys_pwr2 * crys_pwr2;    /* Get the square */
    
    /* Calculate count for axial pointer offset arrays */
    itmp = 2;
    axial_shft = 1;
    /* while (itmp < (_axial_crys * _axial_crys)) { */
    while (itmp < _axial_crys) { 
      itmp *= 2;         /* Get pwr of 2 crystal number */
      axial_shft++;       /*   and get the "shift" */
    }
    axial_pwr2 = itmp;                   /* Save the "offset" */
    axial_pwr2_sq = axial_pwr2 * axial_pwr2;     /* Get the square */
    
    /* "Clear" the decay and gating factors */
    decay_factor = 1.0F;
    gating_factor = 1.0F;
    
    /* Get pointer to starting sino */
    cur_sino = sino; 
         
    /* Check crystal efficiencies for < 0 and get total (NOTE only for "trues") */
    eff_tot = 0;
    for (i = 0; i < (_axial_crys * _crys_per_ring); i++) {
      if (crys_hist[i] < 0) crys_hist[i] = 0;
      eff_tot += crys_hist[i];
    }
    
    /* Quick and dirty..., but works... */
    if (_norm_sino_in) {
      /* Get the input scale factor */
      frscale = _plist_info->sub_hdr.scale_factor;
      /* Assume that we're doing ONLY a frame at a time. */
      /*   So, read a frame's worth of data from the input blank sinogram */
      for (k = 0; k < _tot_Z; k++) {
        /* Get pointer to current sinogram */
        //tmp_ptr = &sino[k * sino_size];
        ftmp_ptr = &fsino[k * sino_size];
        /* First read the current blank sinogram -- do the "int" */
        //rtn_cnt = Data_Read(_plist_info, (char *) tmp_ptr, 
        //                    PROC_INT, sino_size);
        rtn_cnt = Data_Read(_plist_info, (char *) ftmp_ptr, 
                            PROC_FLOAT, sino_size);
        if (rtn_cnt != sino_size) {     /* Check for errors */
          ErrStr = Data_Error(_plist_info);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }
    
    /* Calculate normalization from either a cylinder or the 
       rotating point source.
    */
    if (_cyl_norm) {
      sprintf(ErrBuf, "Generating cylinder normalization.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      /* Calculate normalization from cylinder, including 
         correction for attenuation. Convert data to represent 
         a rotating plane source and find min, max, total, and 
         average. Generate norm as average/value. 
      */
      /* The first step is to find the "center" of the cylinder 
         at different planes to "orient" the cylinder norm. Use 
         planes 1/3 and 2/3 into axial FOV and combine 3 adjacent 
         planes for a few more statistics. The "center" is found 
         using the "center of masses".
      */
      for (i = 0; i < (nprojs / 2); i++) {
        /* Get current length "through" cylinder*/
        rtmp = ((float) i + 0.5F) * (_trans_pitch / 2.0F);    /* Current "x" */
        if (rtmp < _ptsrc_radius) {
          rtmp = (2.0F * (float) sqrt((_ptsrc_radius * _ptsrc_radius) - 
                            (rtmp * rtmp))) / 10.0F;
          pl_src[(nprojs / 2) + i] = 1.0F / rtmp;
          rtmp = (float) exp(DEF_MU * rtmp);        /* Get attn corr value */
          pl_src[(nprojs / 2) + i] *= rtmp;
          pl_src[(nprojs / 2) - i - 1] = pl_src[(nprojs / 2) + i];
        } else {        /* Set norm value to 0.0 outside the cylinder */
          pl_src[(nprojs / 2) + i] = 0.0F;
          pl_src[(nprojs / 2) - i - 1] = 0.0F; 
        }
      }
      /* Setup the "un-arc correcting" */
      Setup_Model_Arc_Correction(_pModel, nprojs, otemp, f1, f2, FALSE);
      /* Do the "un-arc correction" */
      /* Unarc_Correction(nprojs, pl_src, otemp, f1, f2, FALSE); */
      /* Output each sinogram */
      /* fwrite(pl_src, sizeof(float), nprojs, out); */
      if (_norm_type == PLANE_NORM) {
        /* It's just an inversion */
        for (i = 0; i < num_sinos; i++) {
          smin = LARGEF;              /* Reset all min, max, etc. */
          smax = NLARGEF;
          scnts = 0.0F;
          savg = 0.0F;
          off_Z = 0;
          for (j = 0; j < nSegs; j++) {
            /* Clear current average count */
            avg_seg_cnt[j] = 0.0F;
            cur_Axis = (j + 1) / 2;     /* Get current axis */
            /* Get # of planes in current segment */
            if (j == 0) cur_Z = _max_Z;
            else cur_Z = z_elems[cur_Axis];
            for (k = 0; k < cur_Z; k++) {
              /* Clear current average count */
              avg_Z_cnt[k] = 0.0F;
              for (l = 0; l < nangs; l++) {
                /* Get current "crystal" position in array */
                cur_view = (l % _trans_crys_per_blk) * nprojs;
                /* Clear current average count */
                avg_theta_cnt[l] = 0.0F;
                scnts_tmp = 0.0F;
                /* Get pointer to current position */
                tmp_ptr = &sino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                c_o_m = icenter_of_mass(tmp_ptr, nprojs_d8, nprojs);
                rtmp = c_o_m - (float) nprojs_d2;
                del_rc = (int) rtmp;
                for (ii = 0; ii < nprojs; ii++) {
                  /* Add to current block histogram */
                  //blk_hist[cur_view + ii] += *tmp_ptr;
                  //blk_avg[ii] += *tmp_ptr;
                  if (((ii + del_rc) >= 0) && ((ii + del_rc) < nprojs)) {
                    rtmp = *ftmp_ptr * pl_src[ii + del_rc];
                  } else rtmp = 0.0F;
                  if (rtmp <= 0.0F) rtmp = 0.0F;
                  if (rtmp < smin) smin = rtmp;
                  if (rtmp > smax) smax = rtmp;
                  scnts_tmp += rtmp;
                  *ftmp_ptr = rtmp;
                  //tmp_ptr++;
                  ftmp_ptr++;
                }
                /* Calculate "theta" mean and set norm */
                avg_theta_cnt[l] = scnts_tmp / (float) nprojs;
                /* Add to "plane" mean */
                avg_Z_cnt[k] += avg_theta_cnt[l];
                /* Get pointer to current position */
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                /* Set current theta norms... */
                for (ii = 0; ii < nprojs; ii++) {
                  if (avg_theta_cnt[l] > 0.0F) {
                    *ftmp_ptr = (*ftmp_ptr / avg_theta_cnt[l]);
                  } else {
                    *ftmp_ptr = 0.0F;
                  }
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0F;
                  ftmp_ptr++;
                }
              }
              /* Calculate current "plane" mean and set norm */
              avg_Z_cnt[k] = (avg_Z_cnt[k] / (float) nangs);
              /* Add to "segment" mean */
              avg_seg_cnt[j] += avg_Z_cnt[k];
              /* "Fix" norm for all angles */
              for (l = 0; l < nangs; l++) {
                /* Calculate current "theta" norm...  */
                if (avg_Z_cnt[k] > 0.0F) {
                  avg_theta_cnt[l] = (avg_theta_cnt[l] / avg_Z_cnt[k]);
                } else {
                  avg_theta_cnt[l] = 0.0F;
                }
                /* Get pointer to current position */
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                /* Set current theta norms... */
                for (ii = 0; ii < nprojs; ii++) {
                  *ftmp_ptr = (*ftmp_ptr * avg_theta_cnt[l]);
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                  ftmp_ptr++;
                }
              }
            }
            /* Calculate current "segment" mean and set norm */
            avg_seg_cnt[j] = (avg_seg_cnt[j] / (float) cur_Z);
            /* Add to current "sino" mean */
            savg += avg_seg_cnt[j];
            /* "Fix" norm for all planes... */
            for (k = 0; k < cur_Z; k++) {
              /* Calculate current "plane" norm */
              avg_Z_cnt[k] = (avg_Z_cnt[k] / avg_seg_cnt[j]);
              /* Get pointer to current position */
              ftmp_ptr = &fsino[(i * tot_sino_size) + 
                              ((off_Z + k) * sino_size)];
              /* Set current sinogram norms... */
              for (l = 0; l < sino_size; l++) {
                *ftmp_ptr = (*ftmp_ptr * avg_Z_cnt[k]);
                if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                ftmp_ptr++;
              }
            }
            /* Get "new" offset */
            off_Z += cur_Z;
          }
          /* Calculate current "sinogram" mean and set norm */
          savg = (savg / (float) nSegs);
          /* Zero offset */
          off_Z = 0;
          /* "Fix" norm for all segments */
          for (j = 0; j < nSegs; j++) {
            cur_Axis = (j + 1) / 2;     /* Get current axis */
            /* Get # of planes in current segment */
            if (j == 0) cur_Z = _max_Z;
            else cur_Z = z_elems[cur_Axis];
            /* Calculate current "segment" norm */
            if (savg > 0.0) {
              avg_seg_cnt[j] = avg_seg_cnt[j] / savg;
            } else {
              avg_seg_cnt[j] = 0.0;
            }
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                              (off_Z * sino_size)];
            /* Set current segment norms... */
            for (k = 0; k < cur_Z; k++) {
              for (l = 0; l < nangs; l++) {
                /* Get current "crystal" position in array */
                cur_view = (l % _trans_crys_per_blk) * nprojs;
                for (ii = 0; ii < nprojs; ii++) {
                  /*
                  *ftmp_ptr = (*ftmp_ptr * crys_inter[cur_view + ii] * 
                                           avg_seg_cnt[j]); */
                  *ftmp_ptr = (*ftmp_ptr * avg_seg_cnt[j]);
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                  ftmp_ptr++;
                }
              }
            }
            /* Get "new" offset */
            off_Z += cur_Z;
          }
        }
        /* "Norm" counts have been calculated and set, now
           calculate the "true" normalization values */
        for (i = 0; i < num_sinos; i++) {
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (*ftmp_ptr > MIN_NORM) *ftmp_ptr = (1.0F / *ftmp_ptr);
            else *ftmp_ptr = _out_of_bounds_norm;
            /* if (*ftmp_ptr > MIN_NORM) *ftmp_ptr = (1.0F / *ftmp_ptr); */
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                          smin, smax, scnts, savg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        }
      } else {
        /* Norm as "component"-based */
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, "Generating cylinder component normalization.\n");
          fprintf(_log_ptr, "Calculating crystal interference correction.\n");
        }
        fprintf(stdout, "Generating cylinder component normalization.\n");
        fprintf(stdout, "Calculating crystal interference correction.\n");
        fzero(f1, MAXTEMP);
        fzero(f2, MAXTEMP);
        /* calculate the crystal interference pattern and average */
        for (i = 0; i < num_sinos; i++) {
          tmp_ptr = &sino[i * tot_sino_size];   /* Set pointers to sinos */
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < _tot_Z; j++) {
            scnts_tmp = 0.0;
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              c_o_m = icenter_of_mass(tmp_ptr, nprojs_d8, nprojs);
              //c_o_m = center_of_mass(ftmp_ptr, nprojs_d8, nprojs);
              rtmp = c_o_m - (float) nprojs_d2;
              del_rc = (int) rtmp;
              for (l = 0; l < nprojs; l++) {
                
                blk_hist[cur_view + l] += *tmp_ptr;
                blk_avg[l] += *tmp_ptr;
                if (((l + del_rc) >= 0) && ((l + del_rc) < nprojs)) {
                  rtmp = (float) *tmp_ptr * pl_src[l + del_rc];
                } else rtmp = 0.0;
                
                /*
                f1[cur_view + l] += (int) *ftmp_ptr;
                f2[l] += (int) *ftmp_ptr;
                if (((l + del_rc) >= 0) && ((l + del_rc) < nprojs)) {
                  rtmp = *ftmp_ptr * pl_src[l + del_rc];
                } else rtmp = 0.0;
                */
                *ftmp_ptr = rtmp;
                tmp_ptr++;
                ftmp_ptr++;
              }
            }
          }
        }
        /* Get crystal interference pattern */
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            if (blk_avg[j] > 0) {
              rtmp = (float) blk_hist[cur_view + j] / (float) blk_avg[j];
            }
            /*
            if (f2[j] > 0) {
              rtmp = f1[cur_view + j] / f2[j]; 
            } else {
              rtmp = 0.0; 
            }
            */
            crys_inter[cur_view + j] = rtmp;
          }
        }
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter[i] *= (float) _trans_crys_per_blk;
        }
        /* Calculate correction for geometry */
        sprintf(ErrBuf, "Calculating geometric correction.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            rtmp = (float) blk_hist[cur_view + j] * crys_inter[cur_view + j];
            //rtmp = f1[cur_view + j] * crys_inter[cur_view + j];
            crys_avg[j] += (rtmp * pl_src[j]);
          }
        }
        /* Apply correction for geometry to crystal interference pattern */
        smin = LARGEF;              /* Reset all min, max, etc. */
        smax = NLARGEF;
        savg = 0.0;
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            rtmp = crys_avg[j] * crys_inter[cur_view + j];
            if (rtmp <= 0.0) rtmp = 0.0;
            if (rtmp < smin) smin = rtmp;
            if (rtmp > smax) smax = rtmp;
            savg += rtmp;
            crys_inter[cur_view + j] = rtmp;
          }
        }
        savg = (savg / (float) study_inter_cnt);    /* Calc average */
        /* Scale crystal interfence pattern based on average */
        if (savg > 0.0) {
          for (i = 0; i < study_inter_cnt; i++) {
            crys_inter[i] = (crys_inter[i] / savg);
          } 
        }
      
        /* Output crystal interference pattern, if needed */
        if (_crys_ptr != NULL) {
          sprintf(ErrBuf, "Writing crystal interference data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                           study_inter_cnt, _crys_ptr);
          if (rtn_cnt != study_inter_cnt) {
            sprintf(ErrBuf, "Error writing crystal interference file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          } 
        }
   
        /* Now calculate the normalization for current span/ring difference */
        sprintf(ErrBuf, "Generating normalization from components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Check for an "input" sinogram */
        if (_norm_sino_in) {
          /* Clear the sinograms */
          for (i = 0; i < num_sinos; i++) {   
            ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
            for (j = 0; j < _tot_Z; j++) {
              fzero(ftmp_ptr, sino_size);
              ftmp_ptr += sino_size;
            }
          }
        }
        /* Fill in the axial offset arrays */
        ftmp_ptr = fsino;
        rtmp = (float) eff_tot / (float) (_axial_crys * _crys_per_ring);
        rtmp = (rtmp * rtmp);
        if (rtmp <= 0.0) {
          sprintf(ErrBuf, "Error with crystal efficiencies.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
    
        /* Get the axial offset */
        for (ay = 0; ay < _axial_crys; ay++) {
          for (by = 0; by < _axial_crys; by++) {
            ssrb_pl = ay + by;                  /* Get SSRB plane value */    
            if (_bin_type == SSRB) {
              if (_span == 1) ssrb_pl /= 2;     /* Check for directs only */
              del_off = ay - by;                /* Get ring diff */
              if (del_off < 0) del_off *= -1;   /* Absolutely */ 
              if (del_off <= _max_rd) {
                itmp = ssrb_pl * sino_size;     /* Set sinogram offset (plane) */ 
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
                del_off = ssrb_pl - ((_max_Z - z_elems[del_axis]) / 2);
                if (cur_axis < 0) {
                  /* Set sinogram offset for negative axis */
                  itmp = del_off + del_z[del_axis] + z_elems[del_axis];
                } else {
                  /* Set sinogram offset */
                  itmp = del_off + del_z[del_axis];
                }
                itmp *= sino_size;  /*  include sino size */ 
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
                  itmp = del_off + del_z[del_axis] + z_elems[del_axis];
                } else {
                  /* Set sinogram offset */
                  itmp = del_off + del_z[del_axis];
                }
                itmp *= sino_size;  /*  include sino size */ 
              } 
            }
            
            /* Get the transaxial offset */
            itmpB = ((_crys_per_ring * 3) / 4);            /* Get starting crystals */
            /* "Fix" the intrinsic rotation due to block positioning */
            itmpB += _intrinsic_crystal_offset; 
            if (itmpB >= _crys_per_ring) itmpB -= _crys_per_ring;
            if (itmpB < 0) itmpB += _crys_per_ring;         /*   or the "other" way */
            itmpA = itmpB + 1;
            for (i = 0; i < nangs; i++) {
              ax = itmpA;                              /* Get starting crystals */
              bx = itmpB;
              for (j = 0; j < _crys_per_ring - 1; j++) {
                if (ax >= _crys_per_ring) ax -= _crys_per_ring; /* Get "correct" crystal */
                if (ax < 0) ax += _crys_per_ring;               /* Get "correct" crystal */
                if (bx >= _crys_per_ring) bx -= _crys_per_ring; /* Get "correct" crystal */
                if (bx < 0) bx += _crys_per_ring;               /* Get "correct" crystal */
    
                /* fprintf(stdout, "%d %d %d %d\n", j, i, ax, bx); */
    
                /* Do ONLY the selected range of projection elements */
                if ((j >= (del_trim - 1)) && (j < (_crys_per_ring - del_trim - 1))) {
                  cur_pr = j - del_trim + 1;
                  /*
                  fprintf(stdout, " Angle: %d  proj: %d  ax: %d  bx: %d.\n", 
                                  i, cur_pr, ax, bx);
                  */
                  /* Add norm value to others */
                  ftmp_ptr[itmp + (i * nprojs) + cur_pr] += 
                              ((float) (crys_hist[ax] * crys_hist[bx]) / 
                               rtmp);
                }
                if (((j / 2) * 2) == j) {
                  ax++;
                } else {
                  bx--;
                }
    
              }
              /* Increment crystal values for next angle */
              itmpA++;
              itmpB++;
            }
          }
        }
        /* Check for output of detector efficiency norm into file */
        if (_debug & DEBUG_COMP_NORM) {
          if (_local) strcpy(str0, _ldrive);
          else strcpy(str0, _rdrive);
          strcat(str0, _test_dir);
          strcat(str0, det_norm_file);
          sprintf(ErrBuf, "Opening detector eff norm file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          /* Open the file by just doing a write with "w+b" */
          fptr = fopen(str0, "wb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening detector eff norm file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE); 
          }
          /* Output each detector efficiency sinogram */
          for (i = 0; i < num_sinos; i++) {   
            ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
            for (j = 0; j < _tot_Z; j++) {
              rtn_cnt = fwrite(ftmp_ptr, sizeof(float), sino_size, fptr);
              if (rtn_cnt != sino_size) {       /* A "real" problem now */
                sprintf(ErrBuf, "Error writing detector eff norm file - %s.", str0);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
                fclose(fptr);
                return(FAILURE); 
              }
              ftmp_ptr += sino_size;
            }
          }
          fclose(fptr);  
        }
        /* Now "correct" for geometry and compute actual norm */
        for (i = 0; i < num_sinos; i++) {
          smin = LARGEF;              /* Reset all min, max, etc. */
          smax = NLARGEF;
          scnts = 0.0;
          savg = 0.0;   
          ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
          for (j = 0; j < _tot_Z; j++) {
            avg_cnt = 0;
            scnts_tmp = 0.0;
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              for (l = 0; l < nprojs; l++) {
                rtmp = crys_inter[cur_view + l] * (*ftmp_ptr);
                if (rtmp <= 0.0) rtmp = 0.0;
                else avg_cnt++;
                if (rtmp < smin) smin = rtmp;
                if (rtmp > smax) smax = rtmp;
                scnts_tmp += rtmp;
                *ftmp_ptr = rtmp;
                ftmp_ptr++;
              }
            }
            //savg += (scnts_tmp / (float) sino_size);
            if (avg_cnt > 0) {
              savg += (scnts_tmp / (float) avg_cnt);
            }
            scnts += scnts_tmp;
          }
          /* The data has been converted and min/max/total found. 
             Now do the average and compute norm */
          /* savg = scnts / (float) (tot_sino_size); */
          savg = (savg / (float) _tot_Z);
          if (savg <= 0.0) savg = 1.0;
          /* Find the number of points above/at/below average */
          above_avg = 0;
          at_avg = 0;
          below_avg = 0;
          izero(hist_avg, 1000);
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            rtmp = *ftmp_ptr;
            if (rtmp > savg) above_avg++;
            else if (rtmp == savg) at_avg++;
            else below_avg++;
            if (smax != 0.0F) {
              scnts = (rtmp / smax) * 999.0F;
              k = (int) scnts;
              if (k < 0) hist_avg[0]++;
              else if (k < 1000) hist_avg[k]++;
              else hist_avg[999]++;
            }
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "Avg: %f  below avg: %ld  at avg: %ld  above avg: %ld.", 
                           savg, below_avg, at_avg, above_avg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          /* Open the file by just doing a write with "w+b" */
          //fptr = fopen("hist_avg.dat", "wb");     /* Open the file */
          //if (fptr == NULL) {                   /* A "real" problem now */
          //  fprintf(stderr, "Error opening avg hist - %s.\n", "hist_avg");
          //  return(FAILURE); 
          //}
          //rtn_cnt = fwrite((char *) hist_avg, sizeof(int), 1000, fptr);
          //if (rtn_cnt != 1000) {                   /* A "real" problem now */
          //  fprintf(stderr, "Error writing avg hist file - %s.\n", "hist_avg");
          //  fclose(fptr);
          //  return(FAILURE); 
          //}
          //fclose(fptr);
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (savg > 0.0) {
              rtmp = *ftmp_ptr / savg;
            } else {
              rtmp = 0.0;
            }
            if (rtmp < MIN_NORM) *ftmp_ptr = 0.0;
            //if (rtmp > 0.01) *ftmp_ptr = rtmp;
            //else *ftmp_ptr = 1.0;
            //if (rtmp > MIN_NORM) *ftmp_ptr = (savg / *ftmp_ptr);
            //else *ftmp_ptr = 1.0;
            ftmp_ptr++;
          }
          /* Recompute average */
          savg = 0.0;   
          ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
          for (j = 0; j < _tot_Z; j++) {
            avg_cnt = 0;
            scnts_tmp = 0.0;
            for (k = 0; k < sino_size; k++) {
              rtmp = *ftmp_ptr;
              if (rtmp <= 0.0) rtmp = 0.0;
              else avg_cnt++;
              scnts_tmp += rtmp;
              ftmp_ptr++;
            }
            //savg += (scnts_tmp / (float) sino_size);
            if (avg_cnt > 0) {
              savg += (scnts_tmp / (float) avg_cnt);
            }
          }
          /* Now do the average and compute norm */
          /* savg = scnts / (float) (tot_sino_size); */
          savg = (savg / (float) _tot_Z);
          if (savg <= 0.0) savg = 1.0F;
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (savg > 0.0F) {
              rtmp = *ftmp_ptr / savg;
            } else {
              rtmp = 0.0F;
            }
            if (rtmp > MIN_NORM) *ftmp_ptr = 1.0F / rtmp;
            else *ftmp_ptr = _out_of_bounds_norm;
            //if (rtmp > MIN_NORM) *ftmp_ptr = (savg / *ftmp_ptr);
            //else *ftmp_ptr = 1.0F;
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                          smin, smax, scnts, savg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        } 
      }
    } else {
      /* Generate the "correction" of a rotating pt src to a "plane" src */
      for (i = 0; i < (nprojs / 2); i++) {
        rtmp = _radius * _radius;
        rtmp = rtmp / (_ptsrc_radius * _ptsrc_radius);
        rtmp *= (((float) sin(_PI * ((float) i + 0.5F) / (float) _crys_per_ring)) * 
                 ((float) sin(_PI * ((float) i + 0.5F) / (float) _crys_per_ring)));
        if (rtmp < 1.0) {
          rtmp = (float) sqrt(1.0F - rtmp); 
        } else {
          rtmp = 0.0F; 
        }
        pl_src[(nprojs / 2) + i] = rtmp;
        pl_src[(nprojs / 2) - i - 1] = rtmp;
      }
      for (i = 0; i < nprojs; i++) {
        itmp = i - nprojs_d2;
        if (itmp < 0) itmp *= -1;
        rtmp = _radius * _radius;
        rtmp = rtmp / (_ptsrc_radius * _ptsrc_radius);
        rtmp *= (((float) sin(_PI * (float) itmp / (float) _crys_per_ring)) * 
                 ((float) sin(_PI * (float) itmp / (float) _crys_per_ring)));
        if (rtmp < 1.0) {
          rtmp = (float) sqrt(1.0F - rtmp); 
        } else {
          rtmp = 0.0F; 
        }
        pl_src[i] = rtmp;
        pl_src[i] = 1.0F;
      }
      /* Calculate normalization from rotating point source. Convert 
         data to represent a rotating plane source and find min, max, 
         total, and average. Generate norm as average/value. 
      */
      if (_norm_type == PLANE_NORM) {   /* Norm as "inverse" of plane */
        sprintf(ErrBuf, "Generating point source inverse normalization.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Now "correct" for geometry and compute actual norm */
        for (i = 0; i < num_sinos; i++) {
          smin = LARGEF;              /* Reset all min, max, etc. */
          smax = NLARGEF;
          scnts = 0.0;
          savg = 0.0;
          off_Z = 0;
          for (j = 0; j < nSegs; j++) {
            /* Clear current average count */
            avg_seg_cnt[j] = 0.0;
            cur_Axis = (j + 1) / 2;     /* Get current axis */
            /* Get # of planes in current segment */
            if (j == 0) cur_Z = _max_Z;
            else cur_Z = z_elems[cur_Axis];
            for (k = 0; k < cur_Z; k++) {
              /* Clear current average count */
              avg_Z_cnt[k] = 0.0;
              for (l = 0; l < nangs; l++) {
                /* Get current "crystal" position in array */
                cur_view = (l % _trans_crys_per_blk) * nprojs;
                /* Clear current average count */
                avg_theta_cnt[l] = 0.0;
                scnts_tmp = 0.0;
                /* Get pointer to current position */
                //tmp_ptr = &sino[(i * tot_sino_size) + 
                //                ((off_Z + k) * sino_size) + 
                //                (l * nprojs)];
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                for (ii = 0; ii < nprojs; ii++) {
                  /* Add to current block histogram */
                  //blk_hist[cur_view + ii] += *tmp_ptr;
                  //blk_avg[ii] += *tmp_ptr;
                  /* Correct for "cylinder" */
                  rtmp = *ftmp_ptr * pl_src[ii];
                  if (rtmp <= 0.0) rtmp = 0.0;
                  if (rtmp < smin) smin = rtmp;
                  if (rtmp > smax) smax = rtmp;
                  scnts_tmp += rtmp;
                  *ftmp_ptr = rtmp;
                  tmp_ptr++;
                  ftmp_ptr++;
                }
                /* Add to total */
                scnts += scnts_tmp;
                /* Calculate "theta" mean and set norm */
                avg_theta_cnt[l] = scnts_tmp / (float) nprojs;
                /* Get pointer to current position */
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                /* Set current theta norms... */
                /* DFN 11/26/2002 Modified theta norms for "out-of-bounds" points 
                                    to be the "0.0" at the given angle, at this point */
                for (ii = 0; ii < nprojs; ii++) {
                  //*ftmp_ptr = (*ftmp_ptr / scnts_tmp);
                  if (avg_theta_cnt[l] > 0.0) {
                    *ftmp_ptr = (*ftmp_ptr / avg_theta_cnt[l]);
                  } else {
                    *ftmp_ptr = 0.0;
                  }
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                  //if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 1.0;
                  ftmp_ptr++;
                }
                /* Add to "plane" mean */
                avg_Z_cnt[k] += avg_theta_cnt[l];
              }
              /* Calculate current "plane" mean and set norm */
              avg_Z_cnt[k] = (avg_Z_cnt[k] / (float) nangs);
              /* Add to "segment" mean */
              avg_seg_cnt[j] += avg_Z_cnt[k];
              /* "Fix" norm for all angles */
              for (l = 0; l < nangs; l++) {
                /* Calculate current "theta" norm...  */
                if (avg_Z_cnt[k] > 0.0) {
                  avg_theta_cnt[l] = (avg_theta_cnt[l] / avg_Z_cnt[k]);
                } else {
                  avg_theta_cnt[l] = 0.0;
                }
                /* Get pointer to current position */
                ftmp_ptr = &fsino[(i * tot_sino_size) + 
                                ((off_Z + k) * sino_size) + 
                                (l * nprojs)];
                /* Set current theta norms... */
                for (ii = 0; ii < nprojs; ii++) {
                  *ftmp_ptr = (*ftmp_ptr * avg_theta_cnt[l]);
                  if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                  //if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 1.0;
                  ftmp_ptr++;
                }
              }
            }
            /* Calculate current "segment" mean and set norm */
            avg_seg_cnt[j] = (avg_seg_cnt[j] / (float) cur_Z);
            /* Add to current "sino" mean */
            savg += avg_seg_cnt[j];
            /* "Fix" norm for all planes... */
            for (k = 0; k < cur_Z; k++) {
              /* Calculate current "plane" norm */
              if (avg_seg_cnt[j] > 0.0) {
                avg_Z_cnt[k] = (avg_Z_cnt[k] / avg_seg_cnt[j]);
              } else {
                avg_Z_cnt[k] = 0.0;
              }
              /* Get pointer to current position */
              ftmp_ptr = &fsino[(i * tot_sino_size) + 
                              ((off_Z + k) * sino_size)];
              /* Set current sinogram norms... */
              for (l = 0; l < sino_size; l++) {
                *ftmp_ptr = (*ftmp_ptr * avg_Z_cnt[k]);
                if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
                //if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 1.0;
                ftmp_ptr++;
              }
            }
            /* Get "new" offset */
            off_Z += cur_Z;
          }
          /* Calculate current "sinogram" mean and set norm */
          savg = (savg / (float) nSegs);
          /* Zero offset */
          off_Z = 0;
          /* "Fix" norm for all segments */
          for (j = 0; j < nSegs; j++) {
            cur_Axis = (j + 1) / 2;     /* Get current axis */
            /* Get # of planes in current segment */
            if (j == 0) cur_Z = _max_Z;
            else cur_Z = z_elems[cur_Axis];
            /* Calculate current "segment" norm */
            if (savg > 0.0) {
              avg_seg_cnt[j] = (avg_seg_cnt[j] / savg);
            } else {
              avg_seg_cnt[j] = 0.0;
            }
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                              (off_Z * sino_size)];
            /* Set current segment norms... */
            for (k = 0; k < (cur_Z * sino_size); k++) {
              *ftmp_ptr = (*ftmp_ptr * avg_seg_cnt[j]);
              if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
              //if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 1.0;
              ftmp_ptr++;
            }
            /* Get "new" offset */
            off_Z += cur_Z;
          }
        }
        /* "Norm" counts have been calculated and set, now
           calculate the "true" normalization values */
        for (i = 0; i < num_sinos; i++) {
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (*ftmp_ptr > MIN_NORM) *ftmp_ptr = (1.0F / *ftmp_ptr);
            else *ftmp_ptr = _out_of_bounds_norm;
            /* if (*ftmp_ptr > MIN_NORM) *ftmp_ptr = (1.0F / *ftmp_ptr); */
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                          smin, smax, scnts, savg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        } 
      } else {      /* Norm as "component"-based */
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, "Generating point source component normalization.\n");
          fprintf(_log_ptr, "Calculating crystal interference correction.\n");
        }
        fprintf(stdout, "Generating point source component normalization.\n");
        fprintf(stdout, "Calculating crystal interference correction.\n");
        /* calculate the crystal interference pattern and average */
        for (i = 0; i < num_sinos; i++) {
          tmp_ptr = &sino[i * tot_sino_size];   /* Set pointers to sinos */
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < _tot_Z; j++) {
            scnts_tmp = 0.0;
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              for (l = 0; l < nprojs; l++) {
                blk_hist[cur_view + l] += *tmp_ptr;
                blk_avg[l] += *tmp_ptr;
                rtmp = (float) *tmp_ptr * pl_src[l];
                *ftmp_ptr = rtmp;
                tmp_ptr++;
                ftmp_ptr++;
              }
            }
          }
        }
        /* Get crystal interference pattern */
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            if (blk_avg[j] > 0) {
              rtmp = (float) blk_hist[cur_view + j] / (float) blk_avg[j]; 
            } else {
              rtmp = 0.0; 
            }
            crys_inter[cur_view + j] = rtmp;
          }
        }
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter[i] *= (float) _trans_crys_per_blk;
        }
        /* Calculate correction for geometry */
        sprintf(ErrBuf, "Calculating geometric correction.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            rtmp = (float) blk_hist[cur_view + j] * crys_inter[cur_view + j];
            crys_avg[j] += (rtmp * pl_src[j]);
          }
        }
        /* Apply correction for geometry to crystal interference pattern */
        smin = LARGEF;              /* Reset all min, max, etc. */
        smax = NLARGEF;
        savg = 0.0;
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Get current "crystal" position in array */
          cur_view = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            rtmp = crys_avg[j] * crys_inter[cur_view + j];
            if (rtmp <= 0.0) rtmp = 0.0;
            if (rtmp < smin) smin = rtmp;
            if (rtmp > smax) smax = rtmp;
            savg += rtmp;
            crys_inter[cur_view + j] = rtmp;
          }
        }
        savg = (savg / (float) study_inter_cnt);    /* Calc average */
        /* Scale crystal interfence pattern based on average */
        if (savg > 0.0) {
          for (i = 0; i < study_inter_cnt; i++) {
            crys_inter[i] = (crys_inter[i] / savg);
          } 
        }
      
        /* Output crystal interference pattern, if needed */
        if (_crys_ptr != NULL) {
          sprintf(ErrBuf, "Writing crystal interference data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                           study_inter_cnt, _crys_ptr);
          if (rtn_cnt != study_inter_cnt) {
            sprintf(ErrBuf, "Error writing crystal interference file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          } 
        }
   
        /* Now calculate the normalization for current span/ring difference */
        sprintf(ErrBuf, "Generating normalization from components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Check for an "input" sinogram */
        if (_norm_sino_in) {
          /* Clear the sinograms */
          for (i = 0; i < num_sinos; i++) {   
            ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
            for (j = 0; j < _tot_Z; j++) {
              fzero(ftmp_ptr, sino_size);
              ftmp_ptr += sino_size;
            }
          }
        }
        /* Fill in the axial offset arrays */
        ftmp_ptr = fsino;
        rtmp = (float) eff_tot / (float) (_axial_crys * _crys_per_ring);
        rtmp = (rtmp * rtmp);
        if (rtmp <= 0.0) {
          sprintf(ErrBuf, "Error with crystal efficiencies.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
    
        /* Get the axial offset */
        for (ay = 0; ay < _axial_crys; ay++) {
          for (by = 0; by < _axial_crys; by++) {
            ssrb_pl = ay + by;                  /* Get SSRB plane value */    
            if (_bin_type == SSRB) {
              if (_span == 1) ssrb_pl /= 2;     /* Check for directs only */
              del_off = ay - by;                /* Get ring diff */
              if (del_off < 0) del_off *= -1;   /* Absolutely */ 
              if (del_off <= _max_rd) {
                itmp = ssrb_pl * sino_size;     /* Set sinogram offset (plane) */ 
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
                del_off = ssrb_pl - ((_max_Z - z_elems[del_axis]) / 2);
                if (cur_axis < 0) {
                  /* Set sinogram offset for negative axis */
                  itmp = del_off + del_z[del_axis] + z_elems[del_axis];
                } else {
                  /* Set sinogram offset */
                  itmp = del_off + del_z[del_axis];
                }
                itmp *= sino_size;  /*  include sino size */ 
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
                  itmp = del_off + del_z[del_axis] + z_elems[del_axis];
                } else {
                  /* Set sinogram offset */
                  itmp = del_off + del_z[del_axis];
                }
                itmp *= sino_size;  /*  include sino size */ 
              } 
            }
            
            /* Get the transaxial offset */
            itmpB = ((_crys_per_ring * 3) / 4);            /* Get starting crystals */
            /* "Fix" the intrinsic rotation due to block positioning */
            itmpB += _intrinsic_crystal_offset; 
            if (itmpB >= _crys_per_ring) itmpB -= _crys_per_ring;
            if (itmpB < 0) itmpB += _crys_per_ring;         /*   or the "other" way */
            itmpA = itmpB + 1;
            for (i = 0; i < nangs; i++) {
              ax = itmpA;                              /* Get starting crystals */
              bx = itmpB;
              for (j = 0; j < _crys_per_ring - 1; j++) {
                if (ax >= _crys_per_ring) ax -= _crys_per_ring; /* Get "correct" crystal */
                if (ax < 0) ax += _crys_per_ring;               /* Get "correct" crystal */
                if (bx >= _crys_per_ring) bx -= _crys_per_ring; /* Get "correct" crystal */
                if (bx < 0) bx += _crys_per_ring;               /* Get "correct" crystal */
    
                /* fprintf(stdout, "%d %d %d %d\n", j, i, ax, bx); */
    
                /* Do ONLY the selected range of projection elements */
                if ((j >= (del_trim - 1)) && (j < (_crys_per_ring - del_trim - 1))) {
                  cur_pr = j - del_trim + 1;
                  /*
                  fprintf(stdout, " Angle: %d  proj: %d  ax: %d  bx: %d.\n", 
                                  i, cur_pr, ax, bx);
                  */
                  /* Add norm value to others */
                  ftmp_ptr[itmp + (i * nprojs) + cur_pr] += 
                              ((float) (crys_hist[ax] * crys_hist[bx]) / 
                               rtmp);
                }
                if (((j / 2) * 2) == j) {
                  ax++;
                } else {
                  bx--;
                }
    
              }
              /* Increment crystal values for next angle */
              itmpA++;
              itmpB++;
            }
          }
        }
        /* Check for output of detector efficiency norm into file */
        if (_debug & DEBUG_COMP_NORM) {
          if (_local) strcpy(str0, _ldrive);
          else strcpy(str0, _rdrive);
          strcat(str0, _test_dir);
          strcat(str0, det_norm_file);
          sprintf(ErrBuf, "Opening detector eff norm file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          /* Open the file by just doing a write with "w+b" */
          fptr = fopen(str0, "wb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening detector eff norm file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE); 
          }
          /* Output each detector efficiency sinogram */
          for (i = 0; i < num_sinos; i++) {   
            ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
            for (j = 0; j < _tot_Z; j++) {
              rtn_cnt = fwrite(ftmp_ptr, sizeof(float), sino_size, fptr);
              if (rtn_cnt != sino_size) {       /* A "real" problem now */
                sprintf(ErrBuf, "Error writing detector eff norm file - %s.", str0);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
                fclose(fptr);
                return(FAILURE); 
              }
              ftmp_ptr += sino_size;
            }
          }
          fclose(fptr);  
        }
        /* Now "correct" for geometry and compute actual norm */
        for (i = 0; i < num_sinos; i++) {
          smin = LARGEF;              /* Reset all min, max, etc. */
          smax = NLARGEF;
          scnts = 0.0;
          savg = 0.0;   
          ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
          for (j = 0; j < _tot_Z; j++) {
            scnts_tmp = 0.0;
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              for (l = 0; l < nprojs; l++) {
                rtmp = crys_inter[cur_view + l] * (*ftmp_ptr);
                if (rtmp <= 0.0) rtmp = 0.0;
                if (rtmp < smin) smin = rtmp;
                if (rtmp > smax) smax = rtmp;
                scnts_tmp += rtmp;
                *ftmp_ptr = rtmp;
                ftmp_ptr++;
              }
            }
            savg += (scnts_tmp / (float) sino_size);
            scnts += scnts_tmp;
          }
          /* The data has been converted and min/max/total found. 
             Now do the average and compute norm */
          /* savg = scnts / (float) (tot_sino_size); */
          savg = (savg / (float) _tot_Z);
          if (savg <= 0.0) savg = 1.0;
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (savg > 0.0) {
              rtmp = (*ftmp_ptr / savg);
            } else {
              rtmp = 0.0;
            }
            if (rtmp > 0.01) *ftmp_ptr = rtmp;
            else *ftmp_ptr = 0.0;
            //if (rtmp > MIN_NORM) *ftmp_ptr = (savg / *ftmp_ptr);
            //else *ftmp_ptr = 1.0;
            ftmp_ptr++;
          }
          /* Recompute average */
          savg = 0.0;   
          ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
          for (j = 0; j < _tot_Z; j++) {
            scnts_tmp = 0.0;
            for (k = 0; k < sino_size; k++) {
              rtmp = *ftmp_ptr;
              scnts_tmp += rtmp;
              ftmp_ptr++;
            }
            savg += (scnts_tmp / (float) sino_size);
          }
          /* Now do the average and compute norm */
          /* savg = scnts / (float) (tot_sino_size); */
          savg = (savg / (float) _tot_Z);
          if (savg <= 0.0) savg = 1.0F;
          ftmp_ptr = &fsino[i * tot_sino_size];
          for (j = 0; j < tot_sino_size; j++) {
            if (savg > 0.0) {
              rtmp = (*ftmp_ptr / savg);
            } else {
              rtmp = 0.0F;
            }
            if (rtmp > MIN_NORM) *ftmp_ptr = 1.0F / rtmp;
            else *ftmp_ptr = _out_of_bounds_norm;
            //if (rtmp > MIN_NORM) *ftmp_ptr = (savg / *ftmp_ptr);
            //else *ftmp_ptr = 1.0F;
            ftmp_ptr++;
          }
          sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                          smin, smax, scnts, savg);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        } 
      } 
    }
    if (_pblank_info != NULL) {
      sprintf(ErrBuf, "Writing blank sinogram and normalization.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf); 
    } else {
      sprintf(ErrBuf, "Writing normalization.");  
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);  
    }
    /* Check for input Blank sinogram for generating norm */
    if (_norm_sino_in) {
      /* Copy current input Blank subheader to norm subheader */
      ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, psub_hdr);
      if (ErrStr != NULL) {
        sprintf(ErrBuf, "Error copying Blank subheader to norm subheader.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);
      }
      /* Data file pointer */
      Update_Data_Pointer(pnorm_info);
    } else {
      /* Set subheader to current values */
      /* Data file pointer */
      Update_Data_Pointer(pnorm_info);
      /* Frame start time (start of study = 0) */
      psub_hdr->frame_start = (float) _frame_time / _time_ticks;            
      /*   and time in "frame", both in secs */
      //psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      // DFN 07/29/04 Corrected factor for gating time, yet again
      // DFN 07/19/04 Corrected factor for gating time
      //psub_hdr->frame_duration = (float) _hist_time / _time_ticks;
      // DFN 06/11/03 Added correct support for gating time
      psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      if (_use_gating) {
        if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
        else gating_factor = 1.0F;
      } else {  
        // DFN 07/29/04 Adjust factor for "true" histogramming time
        if (_hist_time > 0) {
          gating_factor = ((float) _cur_time / (float) _hist_time);
        } else {
          gating_factor = 1.0F;
        }
      }
      // DFN 06/11/03 Added correct support for gating time 
      /*
      if (_use_gating) {
        psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      } else {
        psub_hdr->frame_duration = (float) _hist_time / _time_ticks;
      }
      */
      /* Store "current" absolute bed position */
      psub_hdr->bed_offset = _horiz_bed_pos;
      psub_hdr->end_bed_offset = _horiz_bed_pos;      /* Static bed position */
      psub_hdr->vertical_bed_offset = _vert_bed_pos;
      /* Store prompts, delays, and trues counters */
      psub_hdr->prompts = _prompt_counter;
      psub_hdr->delays = _delay_counter;
      psub_hdr->trues = _true_counter;
      /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
      psub_hdr->unhist_prompts = _unhist_prompt_counter;
      psub_hdr->unhist_delays = _unhist_delay_counter;
      psub_hdr->unhist_trues = _unhist_true_counter;
      /* Check prompts "total" */
      if ((_prompt_counter + _unhist_prompt_counter) > _prompt_counts_total) {
        _prompt_counts_total = (_prompt_counter + _unhist_prompt_counter);
      }
      psub_hdr->raw_prompts = _prompt_counts_total;
      /* Make sure that the CC delays are >= total */
      if ((_delay_counter + _unhist_delay_counter) > _delay_counts_total) {
        _delay_counts_total = (_delay_counter + _unhist_delay_counter);
      }
      psub_hdr->raw_delays = _delay_counts_total;
      psub_hdr->raw_trues = _prompt_counts_total - _delay_counts_total;
      /* DFN 05/13/03 Added support for prompt/delay rates */
      psub_hdr->prompts_rate = _prompt_rate;
      psub_hdr->delays_rate = _delay_rate;
      /* Check and calculate decay factor */       
      if (_lambda != 0.0) {
        /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
        rtmp = _lambda * psub_hdr->frame_duration;
        if (rtmp == 0.0F) {
          sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                       (1.0F - (float) exp(-rtmp));
        psub_hdr->decay_correction = decay_factor;
      } else {
        decay_factor = 1.0F;
        psub_hdr->decay_correction = 1.0F;
      }
      /* Check for singles being present */
      if (_singles_present) {
        /* Set number of singles rates in array */
        pmain_hdr->number_of_singles = _tot_blks;
        psub_hdr->number_of_singles = _tot_blks;
        /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
        /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
        //if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA */
        //  rtmp = _lambda * psub_hdr->frame_duration;
        //  if (rtmp == 0.0F) rtmp = 1.0F;
        //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
        //} else {
        //  rtmp = 1.0F;
        //}
        /* Store "mean" value for each block and clear them */
        for (i = 0; i < _tot_blks; i++) {
          if (singles_samples[i] > 0) {
            psub_hdr->singles[i] = (singles[i]) / 
                                   (float) singles_samples[i];
          } else {
            psub_hdr->singles[i] = 0.0;
          }
          /* Do the "raw" singles as well */
          if (raw_singles_samples[i] > 0) {
            psub_hdr->raw_singles[i] = (raw_singles[i]) / 
                                       (float) raw_singles_samples[i];
          } else {
            psub_hdr->raw_singles[i] = 0.0;
          }
        }
      } else {
        /* Set number of singles rates in array to "0" */
        pmain_hdr->number_of_singles = 0;
        psub_hdr->number_of_singles = 0;
      }
      /* Get the scale factor - list mode SHOULD NOT have a scale factor */
      psub_hdr->scale_factor = 1.0;
      // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
      psub_hdr->scale_factor *= (decay_factor * gating_factor);
    }
    /* Update "blank" headers, if needed */
    if (_pblank_info != NULL) {
      /* Check for input Blank sinogram for norm */
      if (_norm_sino_in) {
        /* Copy current input Blank subheader to "remapped" blank subheader */
        ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, &_pblank_info->sub_hdr);
        if (ErrStr != NULL) {
          sprintf(ErrBuf, "Error copying Blank subheader to norm subheader.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        /* Data file pointer */
        Update_Data_Pointer(_pblank_info);
        /* Get the scale factor - list mode SHOULD NOT have a scale factor */
        //_pblank_info->sub_hdr.scale_factor = 1.0;
      } else {
        /* Data file pointer */
        Update_Data_Pointer(_pblank_info);
        /* Frame start time (start of study = 0) */
        _pblank_info->sub_hdr.frame_start = (float) _frame_time / _time_ticks;            
        /*   and time in "frame", both in secs */
        //_pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        // DFN 07/29/04 Corrected factor for gating time, yet again
        // DFN 07/19/04 Corrected factor for gating time
        //_pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
        // DFN 06/11/03 Added correct support for gating time
        _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        if (_use_gating) {
          if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
          else gating_factor = 1.0F;
        } else {  
          // DFN 07/29/04 Adjust factor for "true" histogramming time
          if (_hist_time > 0) {
            gating_factor = ((float) _cur_time / (float) _hist_time);
          } else {
            gating_factor = 1.0F;
          }
        }
        // DFN 06/11/03 Added correct support for gating time 
        /*
        if (_use_gating) {
          _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        } else {
          _pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
        }
        */
        /* Store "current" absolute bed position */
        _pblank_info->sub_hdr.bed_offset = _horiz_bed_pos;
        _pblank_info->sub_hdr.end_bed_offset = _horiz_bed_pos;    /* Static bed position */
        _pblank_info->sub_hdr.vertical_bed_offset = _vert_bed_pos;
        /* Store prompts, delays, and trues counters */
        _pblank_info->sub_hdr.prompts = _prompt_counter;
        _pblank_info->sub_hdr.delays = _delay_counter;
        _pblank_info->sub_hdr.trues = _true_counter;
        /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
        _pblank_info->sub_hdr.unhist_prompts = _unhist_prompt_counter;
        _pblank_info->sub_hdr.unhist_delays = _unhist_delay_counter;
        _pblank_info->sub_hdr.unhist_trues = _unhist_true_counter;
        _pblank_info->sub_hdr.raw_prompts = _prompt_counts_total;
        _pblank_info->sub_hdr.raw_delays = _delay_counts_total;
        _pblank_info->sub_hdr.raw_trues = _prompt_counts_total - _delay_counts_total;
        /* DFN 05/13/03 Added support for prompt/delay rates */
        _pblank_info->sub_hdr.prompts_rate = _prompt_rate;
        _pblank_info->sub_hdr.delays_rate = _delay_rate;
        /* Check and calculate decay factor */       
        if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
          rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
          if (rtmp == 0.0F) {
            sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
          decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                         (1.0F - (float) exp(-rtmp));
          _pblank_info->sub_hdr.decay_correction = decay_factor;
        } else {
          decay_factor = 1.0F;
          _pblank_info->sub_hdr.decay_correction = 1.0F;
        }
        /* Get the scale factor - list mode SHOULD NOT have a scale factor */
        _pblank_info->sub_hdr.scale_factor = 1.0;
        // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
        _pblank_info->sub_hdr.scale_factor *= ((decay_factor * gating_factor) / _randoms_scale_factor);
        /* Check for singles being present */
        if (_singles_present) {
          /* Set number of singles rates in array */
          _pblank_info->main_hdr.number_of_singles = _tot_blks;
          _pblank_info->sub_hdr.number_of_singles = _tot_blks;
          /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
          /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
          //if (_lambda != 0.0) {
            /* This is the "counts average" approach, based on NEMA */
          //  rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
          //  if (rtmp == 0.0F) rtmp = 1.0F;
          //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
          //} else {
          //  rtmp = 1.0F;
          //}
          /* Store "mean" value for each block and clear them */
          for (i = 0; i < _tot_blks; i++) {
            if (singles_samples[i] > 0) {
              _pblank_info->sub_hdr.singles[i] = (singles[i]) / 
                                                 (float) singles_samples[i];
            } else {
              _pblank_info->sub_hdr.singles[i] = 0.0;
            }
            /* Do the "raw" singles as well */
            if (raw_singles_samples[i] > 0) {
              psub_hdr->raw_singles[i] = (raw_singles[i]) / 
                                         (float) raw_singles_samples[i];
            } else {
              psub_hdr->raw_singles[i] = 0.0;
            }
          }
          /* Check for deadtime correction - singles SHOULD be available */
          /* Check for global estimate */
          if (_deadtime_type == GlobalSinglesEst) {
            /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
            /* Compute deadtime correction using non-paralyzable model */
            _pblank_info->sub_hdr.deadtime_correction = 
                        Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
            /* Deadtime correction should always be >= 1.0F */
            if (_pblank_info->sub_hdr.deadtime_correction < 1.0F) 
                                      _pblank_info->sub_hdr.deadtime_correction = 1.0;
            /* Put deadtime correction into current scale factor */
            _pblank_info->sub_hdr.scale_factor *= _pblank_info->sub_hdr.deadtime_correction;
          }
        } else {
          /* Set number of singles rates in array to "0" */
          _pblank_info->main_hdr.number_of_singles = 0;
          _pblank_info->sub_hdr.number_of_singles = 0;
        }
      }
      /* Data file pointer */
      Update_Data_Pointer(_pblank_info);
      /* Frame start time (start of study = 0) */
      _pblank_info->sub_hdr.frame_start = (float) _frame_time / _time_ticks;            
      /*   and time in "frame", both in secs */
      //_pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
      // DFN 07/29/04 Corrected factor for gating time, yet again
      // DFN 07/19/04 Corrected factor for gating time
      //_pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
      // DFN 06/11/03 Added correct support for gating time
      _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
      if (_use_gating) {
        if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
        else gating_factor = 1.0F;
      } else {  
        // DFN 07/29/04 Adjust factor for "true" histogramming time
        if (_hist_time > 0) {
          gating_factor = ((float) _cur_time / (float) _hist_time);
        } else {
          gating_factor = 1.0F;
        }
      }
      // DFN 06/11/03 Added correct support for gating time 
      /*
      if (_use_gating) {
        _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
      } else {
        _pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
      }
      */
      /* Store "current" absolute bed position */
      _pblank_info->sub_hdr.bed_offset = _horiz_bed_pos;
      _pblank_info->sub_hdr.end_bed_offset = _horiz_bed_pos;    /* Static bed position */
      _pblank_info->sub_hdr.vertical_bed_offset = _vert_bed_pos;
      /* Store prompts, delays, and trues counters */
      _pblank_info->sub_hdr.prompts = _prompt_counter;
      _pblank_info->sub_hdr.delays = _delay_counter;
      _pblank_info->sub_hdr.trues = _true_counter;
      /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
      _pblank_info->sub_hdr.unhist_prompts = _unhist_prompt_counter;
      _pblank_info->sub_hdr.unhist_delays = _unhist_delay_counter;
      _pblank_info->sub_hdr.unhist_trues = _unhist_true_counter;
      _pblank_info->sub_hdr.raw_prompts = _prompt_counts_total;
      _pblank_info->sub_hdr.raw_delays = _delay_counts_total;
      _pblank_info->sub_hdr.raw_trues = _prompt_counts_total - _delay_counts_total;
      /* DFN 05/13/03 Added support for prompt/delay rates */
      _pblank_info->sub_hdr.prompts_rate = _prompt_rate;
      _pblank_info->sub_hdr.delays_rate = _delay_rate;
      /* Check and calculate decay factor */       
      if (_lambda != 0.0) {
        /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
        rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
        if (rtmp == 0.0F) {
          sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                       (1.0F - (float) exp(-rtmp));
        _pblank_info->sub_hdr.decay_correction = decay_factor;
      } else {
        decay_factor = 1.0F;
        _pblank_info->sub_hdr.decay_correction = 1.0F;
      }
      /* Get the scale factor - list mode SHOULD NOT have a scale factor */
      _pblank_info->sub_hdr.scale_factor = 1.0;
      // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
      _pblank_info->sub_hdr.scale_factor *= ((decay_factor * gating_factor) / _randoms_scale_factor);
      /* Check for singles being present */
      if (_singles_present) {
        /* Set number of singles rates in array */
        _pblank_info->main_hdr.number_of_singles = _tot_blks;
        _pblank_info->sub_hdr.number_of_singles = _tot_blks;
        /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
        /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
        //if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA */
        //  rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
        //  if (rtmp == 0.0F) rtmp = 1.0F;
        //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
        //} else {
        //  rtmp = 1.0F;
        //}
        /* Store "mean" value for each block and clear them */
        for (i = 0; i < _tot_blks; i++) {
          if (singles_samples[i] > 0) {
            _pblank_info->sub_hdr.singles[i] = (singles[i]) / 
                                               (float) singles_samples[i];
          } else {
            _pblank_info->sub_hdr.singles[i] = 0.0;
          }
          /* Do the "raw" singles as well */
          if (raw_singles_samples[i] > 0) {
            psub_hdr->raw_singles[i] = (raw_singles[i]) / 
                                       (float) raw_singles_samples[i];
          } else {
            psub_hdr->raw_singles[i] = 0.0;
          }
        }
        /* Check for deadtime correction - singles SHOULD be available */
        /* Check for global estimate */
        if (_deadtime_type == GlobalSinglesEst) {
          /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
          /* Compute deadtime correction using non-paralyzable model */
          _pblank_info->sub_hdr.deadtime_correction = 
                    Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
          /* Deadtime correction should always be >= 1.0F */
          if (_pblank_info->sub_hdr.deadtime_correction < 1.0F) 
                                    _pblank_info->sub_hdr.deadtime_correction = 1.0;
          /* Put deadtime correction into current scale factor */
          _pblank_info->sub_hdr.scale_factor *= _pblank_info->sub_hdr.deadtime_correction;
        }
      } else {
        /* Set number of singles rates in array to "0" */
        _pblank_info->main_hdr.number_of_singles = 0;
        _pblank_info->sub_hdr.number_of_singles = 0;
      }
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      for (j = 0; j < num_sinos; j++) {
        lmin = MAX_POS_INT32;                /* Minimum value in blank frame */
        lmax = MAX_NEG_INT32;                /* Maximum value in blank frame */
        blmin = LARGEF;                      /* Minimum value in blank frame */
        blmax = NLARGEF;                     /* Maximum value in blank frame */
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        for (k = 0; k < _tot_Z; k++) {
          /* Output each blank sinogram, if needed */
          if (_pblank_info != NULL) {
            /* Get pointer to current sinogram */
            tmp_ptr = &sino[((((i * num_sinos) + j) * _tot_Z) + k) * 
                               sino_size];
            /* Check for remapping */
            if (_remap) {
              remap_sinogram((char *) tmp_ptr, PROC_INT);
              ftmp_ptr = _remap_fsino;
              /* Check for min and max in this plane */
              for (l = 0; l < out_sino_size; l++) {
                if (ftmp_ptr[l] < blmin) blmin = ftmp_ptr[l];     /* Minimum? */
                if (ftmp_ptr[l] > blmax) blmax = ftmp_ptr[l];     /* Maximum? */
              }
              /* Output each blank sinogram */
              ErrStr = Data_Write(_pblank_info, (char *) ftmp_ptr, 
                                  PROC_FLOAT, (unsigned int) out_sino_size);
            } else {
              /* Check for min and max in this plane */
              for (l = 0; l < out_sino_size; l++) {
                if (tmp_ptr[l] < lmin) lmin = tmp_ptr[l];     /* Minimum? */
                if (tmp_ptr[l] > lmax) lmax = tmp_ptr[l];     /* Maximum? */
              }
              /* Output each blank sinogram */
              ErrStr = Data_Write(_pblank_info, (char *) tmp_ptr, 
                                  PROC_INT, (unsigned int) out_sino_size);
            }
            /* Check for errors */        
            if (ErrStr != NULL) {
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
              fprintf(stderr, "%s\n", ErrStr);
              return(FAILURE);
            }
          }
          /* Get pointer to current sinogram */
          ftmp_ptr = &fsino[((((i * num_sinos) + j) * _tot_Z) + k) * 
                             sino_size];
          /* Check for remapping */
          if (_remap) {
            remap_sinogram((char *) ftmp_ptr, PROC_FLOAT);
            ftmp_ptr = _remap_fsino;
          }
          /* Check for min and max in this plane */
          for (l = 0; l < out_sino_size; l++) {
            if (ftmp_ptr[l] < frmin) frmin = ftmp_ptr[l];     /* Minimum? */
            if (ftmp_ptr[l] > frmax) frmax = ftmp_ptr[l];     /* Maximum? */
          }
          /* Output each "float" sinogram */
          ErrStr = Data_Write(pnorm_info, (char *) ftmp_ptr, 
                              PROC_FLOAT, (unsigned int) out_sino_size);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          }
        }
        /* "frame" done, so update "header" for blank, if needed */
        if (_pblank_info != NULL) {
          /* Check for remapping */
          if (_remap) {
            _pblank_info->sub_hdr.minimum = blmin / _randoms_scale_factor;           /* Minimum value in frame */
            _pblank_info->sub_hdr.maximum = blmax / _randoms_scale_factor;           /* Maximum value in frame */
          } else {
            _pblank_info->sub_hdr.minimum = (float) lmin / _randoms_scale_factor;     /* Minimum value in frame */
            _pblank_info->sub_hdr.maximum = (float) lmax / _randoms_scale_factor;     /* Maximum value in frame */
          }
          /* Check for input Blank sinogram... */
          if (_norm_sino_in) {
            ErrStr = Frame_End(_pblank_info, 
                               _input_frame, _input_event, _input_gate, _input_bed);
          } else {
            // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
            /* "frame" done, so update "header" */
            ErrStr = Frame_End(_pblank_info, 
                               _frame_count, local_events[j], _output_gating_bin, _bed);
          }
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          } 
        }
        psub_hdr->minimum = frmin;             /* Minimum value in frame */
        psub_hdr->maximum = frmax;             /* Maximum value in frame */
        /* "frame" done, so update "header" for normalization */
        /*   Check for input Blank sinogram... */
        if (_norm_sino_in) {
          ErrStr = Frame_End(pnorm_info, 
                             _input_frame, _input_event, _input_gate, _input_bed);
        } else {
          // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
          /* "frame" done, so update "header" */
          ErrStr = Frame_End(pnorm_info, 
                             _frame_count, local_events[j], _output_gating_bin, _bed);
        }
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }

    
    /* Get time for writing normalization */
    time(&t1);
    del_t = difftime(t1, t0);
    //fprintf(stdout, " Normalization writing time: %f secs.\n", del_t);
    
    return(SUCCESS);
}


/* init_comp_norm_data

     Subroutine which "initializes" the component normalization data 
    structure, "pcomp_norm_data". The initialization is essentially 
    setting all of the pointers to "NULL". 
 
*/

int init_comp_norm_data(pComp_Norm_Data pcomp_norm_data)
{
    
    /* Check that "pcomp_norm_data" is "real" */
    if (pcomp_norm_data == NULL) return(FAILURE);
    /* Null array pointers */
    pcomp_norm_data->axial_avg = NULL;                   /* Axial ring histogram */
    pcomp_norm_data->faxial_avg = NULL;                  /* Normalized axial ring histogram */
    pcomp_norm_data->axial_prompt = NULL;                /* Axial prompt histogram */
    pcomp_norm_data->axial_delay = NULL;                 /* Axial delay histogram */
    pcomp_norm_data->axial_delay_prompt = NULL;          /* Axial delay/prompt ratio */
    pcomp_norm_data->axial_geo_prompt = NULL;            /* Axial geometric prompt histogram */
    pcomp_norm_data->axial_geo_delay = NULL;             /* Axial geometric delay histogram */
    pcomp_norm_data->axial_geo_delay_prompt = NULL;      /* Axial geometric delay/prompt ratio */
    pcomp_norm_data->angle_avg = NULL;                   /* Normalized transaxial angle histogram */
    pcomp_norm_data->crys_inter_prompt = NULL;           /* Transaxial prompt histogram */
    pcomp_norm_data->crys_inter_delay = NULL;            /* Transaxial delay histogram */
    pcomp_norm_data->crys_inter_delay_prompt = NULL;     /* Transaxial delay/prompt ratio */
    pcomp_norm_data->fcrys_hist = NULL;                  /* "float" crystal efficiency histogram */
    pcomp_norm_data->axial_crys_hist = NULL;             /* "float" axial crystal efficiency histogram */
    pcomp_norm_data->transaxial_crys_hist = NULL;        /* "float" transaxial crystal efficiency histogram */
    pcomp_norm_data->blk_crys_hist = NULL;               /* "float" block crystal efficiency histogram */
    pcomp_norm_data->axial_blk_crys_hist = NULL;         /* "float" axial block crystal efficiency histogram */
    pcomp_norm_data->transaxial_blk_crys_hist = NULL;    /* "float" transaxial block crystal efficiency histogram */
    pcomp_norm_data->avg_sino = NULL;                    /* "Average" sinogram */
    
    return(SUCCESS);
}


/* free_comp_norm_data

     Subroutine which "frees" the component normalization data 
    structure, "pcomp_norm_data", but not "pcomp_norm_data" itself. This 
    allows the user to either "create" the component normalization data 
    structure or have it as a "fixed" variable. 
 
*/

void free_comp_norm_data(pComp_Norm_Data pcomp_norm_data)
{
    
    /* Check that "pcomp_norm_data" is "real" */
    if (pcomp_norm_data == NULL) return;         /* Already freed? */
    /* Check for allocated arrays */
    if (pcomp_norm_data->axial_avg != NULL) free((void *) pcomp_norm_data->axial_avg);
    if (pcomp_norm_data->faxial_avg != NULL) free((void *) pcomp_norm_data->faxial_avg);
    if (pcomp_norm_data->axial_prompt != NULL) free((void *) pcomp_norm_data->axial_prompt);
    if (pcomp_norm_data->axial_delay != NULL) free((void *) pcomp_norm_data->axial_delay);
    if (pcomp_norm_data->axial_delay_prompt != NULL) free((void *) pcomp_norm_data->axial_delay_prompt);
    if (pcomp_norm_data->axial_geo_prompt != NULL) free((void *) pcomp_norm_data->axial_geo_prompt);
    if (pcomp_norm_data->axial_geo_delay != NULL) free((void *) pcomp_norm_data->axial_geo_delay);
    if (pcomp_norm_data->axial_geo_delay_prompt != NULL) free((void *) pcomp_norm_data->axial_geo_delay_prompt);
    if (pcomp_norm_data->angle_avg != NULL) free((void *) pcomp_norm_data->angle_avg);
    if (pcomp_norm_data->crys_inter_prompt != NULL) free((void *) pcomp_norm_data->crys_inter_prompt);
    if (pcomp_norm_data->crys_inter_delay != NULL) free((void *) pcomp_norm_data->crys_inter_delay);
    if (pcomp_norm_data->crys_inter_delay_prompt != NULL) free((void *) pcomp_norm_data->crys_inter_delay_prompt);
    if (pcomp_norm_data->fcrys_hist != NULL) free((void *) pcomp_norm_data->fcrys_hist);
    if (pcomp_norm_data->axial_crys_hist != NULL) free((void *) pcomp_norm_data->axial_crys_hist);
    if (pcomp_norm_data->transaxial_crys_hist != NULL) free((void *) pcomp_norm_data->transaxial_crys_hist);
    if (pcomp_norm_data->blk_crys_hist != NULL) free((void *) pcomp_norm_data->blk_crys_hist);
    if (pcomp_norm_data->axial_blk_crys_hist != NULL) free((void *) pcomp_norm_data->axial_blk_crys_hist);
    if (pcomp_norm_data->transaxial_blk_crys_hist != NULL) free((void *) pcomp_norm_data->transaxial_blk_crys_hist);
    if (pcomp_norm_data->avg_sino != NULL) free((void *) pcomp_norm_data->avg_sino);
    
}


/* create_comp_norm_data

     Subroutine which "creates" the component normalization data 
    structure, "pcomp_norm_data", but not "pcomp_norm_data" itself. This 
    allows the user to either "create" the component normalization data 
    structure or have it as a "fixed" variable. 

*/

int create_comp_norm_data(pComp_Norm_Data pcomp_norm_data)
{
    int i, Errflg, itmp, nprojs, nangs, sino_size;
    int crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int tot_crys, study_inter_cnt;
    int crys_pwr2_sq, axial_pwr2_sq;
    
    //double del_t;
    time_t t0;
    
    char ErrBuf[STRLEN];
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    
    nprojs = _study_projs;                    /* Get # of projection elements */
    nangs = _def_angles;                    /*   and # of transaxial angles */
    sino_size = nangs * nprojs;             /*   sinogram size */
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    /* Count for crystal interference arrays */
    if (nprojs < _def_projs) study_inter_cnt = _def_projs * _trans_crys_per_blk;
    else study_inter_cnt = nprojs * _trans_crys_per_blk;
    
    /* Calculate count for transaxial pointer offset arrays */
    itmp = 2;
    crys_shft = 1;
    while (itmp < _crys_per_ring)  {
      itmp *= 2;      /* Get pwr of 2 crystal number */
      crys_shft++;     /*   and get number of shifts */
    }
    crys_pwr2 = itmp;                        /* Save the "offset" */
    crys_pwr2_sq = crys_pwr2 * crys_pwr2;    /* Get the square */
    
    /* Calculate count for axial pointer offset arrays */
    itmp = 2;
    axial_shft = 1;
    /* while (itmp < (_axial_crys * _axial_crys)) { */
    while (itmp < _axial_crys) { 
      itmp *= 2;         /* Get pwr of 2 crystal number */
      axial_shft++;       /*   and get the "shift" */
    }
    axial_pwr2 = itmp;                   /* Save the "offset" */
    axial_pwr2_sq = axial_pwr2 * axial_pwr2;     /* Get the square */
    
    /* Setup the axial ring histogram */
    pcomp_norm_data->axial_avg = (int *) malloc((unsigned int) axial_pwr2_sq * sizeof(int));
    if (pcomp_norm_data->axial_avg == NULL) {
      sprintf(ErrBuf, " Memory allocation error for axial ring histogram: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    pcomp_norm_data->faxial_avg = (float *) malloc((unsigned int) axial_pwr2_sq * sizeof(float));
    if (pcomp_norm_data->faxial_avg == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float axial ring histogram: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    
    /* Setup the axial prompt/delay histograms */
    pcomp_norm_data->axial_prompt = (float *) malloc((unsigned int) axial_pwr2_sq * sizeof(float));
    if (pcomp_norm_data->axial_prompt == NULL) {
      sprintf(ErrBuf, " Memory allocation error for axial prompt histogram: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    pcomp_norm_data->axial_delay = (float *) malloc((unsigned int) axial_pwr2_sq * sizeof(float));
    if (pcomp_norm_data->axial_delay == NULL) {
      sprintf(ErrBuf, " Memory allocation error for axial delay histogram: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    pcomp_norm_data->axial_delay_prompt = (float *) malloc((unsigned int) axial_pwr2_sq * sizeof(float));
    if (pcomp_norm_data->axial_delay_prompt == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float axial delay_prompt ratio: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    
    /* Setup the axial geometric prompt/delay histograms */
    pcomp_norm_data->axial_geo_prompt = (int *) malloc((unsigned int) axial_pwr2_sq * sizeof(int));
    if (pcomp_norm_data->axial_geo_prompt == NULL) {
      sprintf(ErrBuf, " Memory allocation error for axial geometric prompt histogram: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    pcomp_norm_data->axial_geo_delay = (int *) malloc((unsigned int) axial_pwr2_sq * sizeof(int));
    if (pcomp_norm_data->axial_geo_delay == NULL) {
      sprintf(ErrBuf, " Memory allocation error for axial geometric delay histogram: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(int)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    pcomp_norm_data->axial_geo_delay_prompt = (float *) malloc((unsigned int) axial_pwr2_sq * sizeof(float));
    if (pcomp_norm_data->axial_geo_delay_prompt == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float axial geometric delay_prompt ratio: %ul bytes.", 
              ((unsigned int) axial_pwr2_sq * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear axial ring histograms */
    for (i = 0; i < axial_pwr2_sq; i++) {
      pcomp_norm_data->axial_avg[i] = 0L;
      pcomp_norm_data->faxial_avg[i] = 0.0F;
      
      pcomp_norm_data->axial_prompt[i] = 0.0F;
      pcomp_norm_data->axial_delay[i] = 0.0F;
      pcomp_norm_data->axial_delay_prompt[i] = 0.0F;
      
      pcomp_norm_data->axial_geo_prompt[i] = 0L;
      pcomp_norm_data->axial_geo_delay[i] = 0L;
      pcomp_norm_data->axial_geo_delay_prompt[i] = 0.0F;
    }
    
    
    /* Setup the transaxial angle average */
    itmp = _tot_Z * nangs;
    pcomp_norm_data->angle_avg = (float *) malloc((unsigned int) itmp * sizeof(float));
    if (pcomp_norm_data->angle_avg == NULL) {
      sprintf(ErrBuf, " Memory allocation error for transaxial angle average: %ul bytes.", 
              ((unsigned int) itmp * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear transaxial angle average */
    for (i = 0; i < itmp; i++) {
      pcomp_norm_data->angle_avg[i] = 0.0F;
    }
    
    /* Setup the transaxial prompt/delay histograms */
    pcomp_norm_data->crys_inter_prompt = (float *) malloc((unsigned int) study_inter_cnt * sizeof(float));
    if (pcomp_norm_data->crys_inter_prompt == NULL) {
      sprintf(ErrBuf, " Memory allocation error for transaxial prompt histogram: %ul bytes.", 
              ((unsigned int) study_inter_cnt * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    pcomp_norm_data->crys_inter_delay = (float *) malloc((unsigned int) study_inter_cnt * sizeof(float));
    if (pcomp_norm_data->crys_inter_delay == NULL) {
      sprintf(ErrBuf, " Memory allocation error for transaxial delay histogram: %ul bytes.", 
              ((unsigned int) study_inter_cnt * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    pcomp_norm_data->crys_inter_delay_prompt = (float *) malloc((unsigned int) study_inter_cnt * sizeof(float));
    if (pcomp_norm_data->crys_inter_delay_prompt == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float axial delay_prompt ratio: %ul bytes.", 
              ((unsigned int) study_inter_cnt * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear transaxial prompt/delay histogram and ratio */
    for (i = 0; i < study_inter_cnt; i++) {
      pcomp_norm_data->crys_inter_prompt[i] = 0.0F;
      pcomp_norm_data->crys_inter_delay[i] = 0.0F;
      pcomp_norm_data->crys_inter_delay_prompt[i] = 0.0F;
    }
    
    /* Setup the "float" crystal efficiency histograms */
    pcomp_norm_data->fcrys_hist = (float *) malloc((unsigned int) tot_crys * sizeof(float));
    if (pcomp_norm_data->fcrys_hist == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float crystal efficiency histogram: %ul bytes.", 
              ((unsigned int) tot_crys * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    
    /* Clear "float" crystal efficiency histogram */
    for (i = 0; i < tot_crys; i++) {
      pcomp_norm_data->fcrys_hist[i] = 0.0F;
    }
    
    /* Setup the "float" axial crystal efficiency histograms */
    pcomp_norm_data->axial_crys_hist = (float *) malloc((unsigned int) _axial_crys * sizeof(float));
    if (pcomp_norm_data->axial_crys_hist == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float axial crystal efficiency histogram: %ul bytes.", 
              ((unsigned int) _axial_crys * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear "float" axial crystal efficiency histogram */
    for (i = 0; i < _axial_crys; i++) {
      pcomp_norm_data->axial_crys_hist[i] = 0.0F;
    }
    
    /* Setup the "float" transaxial crystal efficiency histograms */
    pcomp_norm_data->transaxial_crys_hist = (float *) malloc((unsigned int) _crys_per_ring * sizeof(float));
    if (pcomp_norm_data->axial_crys_hist == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float transaxial crystal efficiency histogram: %ul bytes.", 
              ((unsigned int) _crys_per_ring * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear "float" transaxial crystal efficiency histogram */
    for (i = 0; i < _crys_per_ring; i++) {
      pcomp_norm_data->transaxial_crys_hist[i] = 0.0F;
    }
    
    /* Setup the "float" block crystal efficiency histogram */
    itmp = _axial_crys_per_blk * _trans_crys_per_blk;
    pcomp_norm_data->blk_crys_hist = (float *) malloc((unsigned int) itmp * sizeof(float));
    if (pcomp_norm_data->blk_crys_hist == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float block crystal efficiency histogram: %ul bytes.", 
              ((unsigned int) itmp* sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear the histogram */
    for (i = 0; i < itmp; i++) {
      pcomp_norm_data->blk_crys_hist[i] = 0.0F;
    }
    
    /* Setup the "float" axial block crystal efficiency histogram */
    itmp = _axial_crys_per_blk;
    pcomp_norm_data->axial_blk_crys_hist = (float *) malloc((unsigned int) itmp * sizeof(float));
    if (pcomp_norm_data->axial_blk_crys_hist == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float axial block crystal efficiency histogram: %ul bytes.", 
              ((unsigned int) itmp* sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear the histogram */
    for (i = 0; i < itmp; i++) {
      pcomp_norm_data->axial_blk_crys_hist[i] = 0.0F;
    }
    
    /* Setup the "float" block crystal efficiency histogram */
    itmp = _trans_crys_per_blk;
    pcomp_norm_data->transaxial_blk_crys_hist = (float *) malloc((unsigned int) itmp * sizeof(float));
    if (pcomp_norm_data->transaxial_blk_crys_hist == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float transaxial block crystal efficiency histogram: %ul bytes.", 
              ((unsigned int) itmp * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear the histogram */
    for (i = 0; i < itmp; i++) {
      pcomp_norm_data->transaxial_blk_crys_hist[i] = 0.0F;
    }
    
    /* Setup the "average" sinogram */
    pcomp_norm_data->avg_sino = (float *) malloc((unsigned int) (2 * sino_size) * sizeof(float));
    if (pcomp_norm_data->avg_sino == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float average sinogram: %ul bytes.", 
              ((unsigned int) (2 * sino_size) * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Clear "float" crystal efficiency histogram */
    for (i = 0; i < (2 * sino_size); i++) {
      pcomp_norm_data->avg_sino[i] = 0.0F;
    }
    
    /* Completed successfully */
    return(SUCCESS);
}


/* output_comp_norm

      This subroutine generates a component-based normalization from a rotating 
    source based on parameters setup within the main routine. Both SSRB and 
    full 3D normalizations are supported. 

*/

int output_comp_norm(pHist_Data phist_data, pData_Info pnorm_info)
{
    int i, ii, j, k, l, Errflg, itmp, nprojs, nangs, sino_size, out_sino_size;
    int cur_Z, cur_Axis, nSegs, off_Z, nprojs_d2, nprojs_d4, nprojs_d8;
    int cpr_d2, cpr_d4, cpr_d8;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, ax, ay, bx, by, bx_start, cur_pr;
    int del_off, ssrb_pl, del_axis, cur_axis;
    int tot_crys, def_inter_cnt, study_inter_cnt, itmpA, itmpB, axial_offset, prompt;
    int r_theta, calc_proj, calc_theta, calc_ring_diff, calc_axis, calc_plane_offset;
    int cur_view, skip_hist, local_events[2];
    int expected_scan_count, actual_scan_count, min_scans, scan_step, pass_step;
    int next_comp_pass, nrm_smooth;
    
    int num_sinos, tot_sinos, tot_sino_size, lmin, lmax, ltmp, sino_ptr;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, rtn_cnt, eff_tot;
    int axial_crys_sq;
    
    int *crys_hist=NULL, *axial_avg=NULL, *ltmp_ptr=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    int *axial_geo_prompt=NULL, *axial_geo_delay=NULL;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *sino=NULL, *cur_sino=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    
    float pl_src[MAXPROJS], axial_geo[MAX_PLANES], pl_cnt[MAX_PLANES];
    float rtmp, smin, smax, scnts, scnts_tmp, savg, frmin, frmax, direct_corr;
    float blmin, blmax, frscale, decay_factor, gating_factor;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL, *fcrys_hist=NULL, *faxial_avg=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    float *crys_inter_prompt=NULL, *crys_inter_delay=NULL;
    float *axial_prompt=NULL, *axial_delay=NULL;
    float *axial_delay_prompt=NULL, *crys_inter_delay_prompt=NULL;
    float *angle_avg=NULL, *angle_ptr=NULL, *avg_sino=NULL, *axial_geo_delay_prompt=NULL;
    float *axial_crys_hist=NULL, *transaxial_crys_hist=NULL;
    float *blk_crys_hist=NULL, *axial_blk_crys_hist=NULL, *transaxial_blk_crys_hist=NULL;
    
    double del_t;
    time_t t0, t1, t2;
    
    int64_t local_coins, next_coins;
    
    char str0[STRLEN], ErrBuf[STRLEN], *ErrStr;
    
    Comp_Norm_Data comp_norm_data;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    
    FILE *fptr;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &pnorm_info->main_hdr;
    psub_hdr = &pnorm_info->sub_hdr;
    
    /* Set minimum number of scans for component normalization */
    //min_scans = 6;
    min_scans = 3;
    
    /* Check for internal listmode histogramming */
    if (!_norm_list_done) {
      /* Clear times, etc. Make it look just like the beginning */
      _start_time = -1;                   /* "Clear" start time of acquisition */
      _elapsed_time = -1;                 /* "Clear" elapsed time */
      _hist_time = -1;                    /* "Clear" histogramming time */
      _frame_time = -1;                   /* Frame start time - relative to start */
      _cur_time = -1;                     /* Current time of THIS frame - relative */
      _prev_time = -1;                    /* Previous time */
      //_frame_start = -1;                  /* Frame start time - from user */
      _rollcnt = 0;                       /* Time "rollover" count */
      _first_time_mark = -1;              /* First time mark value */
      _last_time_mark = -1;               /* Last time mark value */
      /* These are for output of dynamic frames */
      _prev_start = -1;                   /* Previous frame start time, */
      _prev_duration = -1;                /*   frame duration, */
      _new_frame_time = -1;               /*   and new frame start time */
      _optical_time = -101;             /*   previous optical switch time. */
      _end_of_frame = FALSE;            /* Clear "end of frame" */
      /* Clear prompts, delays, and trues counters */
      _sync_error_counter = 0L;       /* "sync" error counter */
      _event_counter = 0L;            /* Event counter */
      _rcved_prompts = 0L;            /* Received prompt counter */
      _rcved_delays = 0L;             /* Received delay counter */    
      _prompt_counter = 0L;           /* Prompt counter */
      _delay_counter = 0L;            /* Delay counter */
      _true_counter = 0L;             /* True counter */   
      _unhist_prompt_counter = 0L;    /* Unhistogrammed prompt counter */   
      _unhist_delay_counter = 0L;     /* Unhistogrammed delay counter */   
      _unhist_true_counter = 0L;      /* Unhistogrammed true counter */
      _scatter_counter = 0L;          /* Scatter prompt counter */
      _scatter_delay_counter = 0L;    /* Scatter delays counter */
      _time_counter = 0L;             /* Time counter */
      _tevent_counter = 0L;           /* Total events counter */
      _tbyte_counter = 0L;            /* Total bytes used counter */
      _singles_counter = 0L;          /* Total singles acquired */
      _ptsrc_singles_counter = 0L;    /* Total "ptsrc" singles acquired */
      _event_singles_counter = 0L;    /* Total "coincidence" singles acquired */
      _invalid_crystal_counter = 0L;  /* Invalid crystal event counter */
      _unk_tag_counter = 0L;          /* Unknown tag counter */
      _unk_event_counter = 0L;        /* Unknown event counter */
      _skip_counter = 0L;             /* "Skipped" event counter */
      _unused_counter = 0L;           /* "Unused" event counter */
      _sync_bytes_lost = 0L;          /* Lost bytes due to sync errors */
      /* DFN 05/12/03 Prompt/delay rates */
      _counter_channel = -1;            /* Counter channel */
      _rcved_count = 0L;                /* Received count */
      _prompt_rate = 0L;                /* Prompt rate - averaged over frame */
      _delay_rate = 0L;                 /* Delay rate - averaged over frame */
      _prompt_counts_total = 0L;        /* "Total" of received prompt counts */
      _delay_counts_total = 0L;         /* "Total" of received delay counts */
      _prompt_rcv_count = 0L;           /* Count of received prompt counts */
      _delay_rcv_count = 0L;            /* Count of received delay counts */
      /* DFN 11/12/04  Added support for separate channel counts */
      for (i = 0; i < NUM_RATE_COUNTERS; i++) {
        _channel_prompt_counts_total[i] = 0L;       /* "Total" of received prompt counts by channel */
        _channel_delay_counts_total[i] = 0L;        /* "Total" of received delay counts by channel */
      }
      /* Clear gate variables */
      _all_gates_found = FALSE;                /* Is there a gate present? */
      for (i = 0; i < _available_gates; i++) {
        _gate_found[i] = FALSE;       /* Gate found indicator */
        _cur_gate_bin[i] = 0;         /* Current gate bin */
        _gate_cycle_time[i] = 0;      /* Gate cycle time */
        _next_gate_bin_time[i] = 0;   /* Next gate bin time */
        _gate_bin_time[i] = 0.0;      /* Gate bin time */
        _gate_start_time[i] = 0;      /* Last gate bin time (float) */
      }
    }

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    cpr_d4 = _crys_per_ring / 4;
    cpr_d8 = _crys_per_ring / 8;
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                    /* Get # of projection elements */
    nprojs_d2 = nprojs / 2;                 /*    and 1/2 of projections */
    nprojs_d4 = nprojs / 4;                 /*    and 1/4 of projections */
    nprojs_d8 = nprojs / 8;                 /*    and 1/8 of projections */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                    /*   and # of transaxial angles */
    sino_size = nangs * nprojs;             /*   sinogram size */
    /* Check for remapping */
    if (_remap)  out_sino_size = _remap_sino_size;
    else out_sino_size = sino_size;
    
    sprintf(ErrBuf, "Nprojs: %d  nangs: %d   sino_size: %d.", 
            nprojs, nangs, sino_size);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    
    /* Set local pointers to pointers inside the histogram data 
       structure. This simplies the conversion of this code */
    /* Pointers for Z elements information */
    z_elems = phist_data->z_elems;     /* Number of Z elements per segment */
    del_z = phist_data->del_z;       /* Total of Z elements UP TO segment */
    /* Pointers for crystal and block histograms - normalization stuff
       in particular, the component-based normalization */
    crys_hist = phist_data->crys_hist;   /* Crystal histogram array */
    blk_hist = phist_data->blk_hist;    /* Block histogram array */
    blk_avg = phist_data->blk_avg;     /* "Average" of block histogram array */
    crys_inter = phist_data->crys_inter;  /* Crystal interference array */
    crys_avg = phist_data->crys_avg;    /* "Average" of crystal interference */
    bucket_hist = phist_data->bucket_hist;   /* TX bucket histogram array */
    geom_profile = phist_data->geom_profile;    /* Geometric profile */
    /* Pointers for the "mean" counts for normalization */
    avg_theta_cnt = phist_data->avg_theta_cnt; /* "Average" counts in each theta */
    avg_Z_cnt = phist_data->avg_Z_cnt;     /* "Average" counts in each plane */
    avg_seg_cnt = phist_data->avg_seg_cnt; /* "Average" counts in each segment */
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    r_offset = phist_data->r_offset;    /* Radial offset */
    theta_offset = phist_data->theta_offset;/* Angular offset */
    rt_offset = phist_data->rt_offset;   /* "Both" radial and angular offset */
    sino_offset = phist_data->sino_offset; /* Sinogram offset */
    /* Pointers for singles rates and number of samples */
    ptsrc_corr = phist_data->ptsrc_corr;      /* Point source correction array */
    singles_samples = phist_data->singles_samples; /* Number of singles samples */
    singles = phist_data->singles;         /* Total singles per block */
    raw_singles_samples = phist_data->raw_singles_samples; /* Number of "raw" singles samples */
    raw_singles = phist_data->raw_singles;         /* Total "raw" singles per block */
    deadtime_delays = phist_data->deadtime_delays;  /* Deadtime delays */
    /* Pointers for actual histogramming arrays */
    sino = phist_data->sino;            /* Integer histogram (sinograms) */
    fsino = phist_data->fsino;          /* Float sinograms */
    blank = phist_data->blank;          /* Float blank sinogram */
    attn = phist_data->attn;            /* Float attenuation correction */
    
    /* Setup "known" header values */
    if (_remap) {
      /* Number of X dimension elements - projections */
      pmain_hdr->x_dim = _remap_projs;                
      /* Number of Y dimension elements - angles */
      pmain_hdr->y_dim = _remap_angles;
    } else {
      /* Number of X dimension elements - projections */
      pmain_hdr->x_dim = nprojs;                
      /* Number of Y dimension elements - angles */
      pmain_hdr->y_dim = nangs;
    }
    /* Calculate the total number of sinograms for current binning type */
    if (_bin_type == SSRB) {     
      /* Number of dimensions */
      pmain_hdr->number_of_dimensions = 3;                 
      /* Number of Z dimension elements - "planes" */
      pmain_hdr->z_dim = _max_Z;                  
      /* Number of W dimension elements - axes */
      pmain_hdr->w_dim = _nAxes;
    } else {
      /* Get # of "axes" for 3D */     
      /* Number of dimensions */
      pmain_hdr->number_of_dimensions = 4;                 
      /* Number of Z dimension elements - "planes" */
      pmain_hdr->z_dim = _max_Z;                  
      /* Number of W dimension elements - axes */
      pmain_hdr->w_dim = _nAxes;
      /* Set number of "changing" elements - i.e. number of "axes" */
      pmain_hdr->num_delta_elements = _nAxes;
      pmain_hdr->delta_elements[0] = _max_Z;  /* Set it in header */ 
      if (_nAxes > 1) {                      /* Add in the planes/axis */
        for (i = 1; i < _nAxes; i++) {
          /* Get current number of "planes" for this axis and 
             it in header */
          pmain_hdr->delta_elements[i] = 2 * z_elems[i];
          /* Check for blank file and normalization */
          if ((_output_mode == NormData) && (_pblank_info != NULL) && 
              (_acq_mode != ACQ_COIN)) {
            _pblank_info->main_hdr.delta_elements[i] = 
                               pmain_hdr->delta_elements[i];
          } 
        }
      }
    }
    /* Check for blank file and normalization */
    if ((_output_mode == NormData) && (_pblank_info != NULL) && 
        (_acq_mode != ACQ_COIN)) {
      /* Number of X dimension elements - projections */
      _pblank_info->main_hdr.x_dim = nprojs;                
      /* Number of Y dimension elements - angles */
      _pblank_info->main_hdr.y_dim = nangs;     
      /* Number of dimensions */
      _pblank_info->main_hdr.number_of_dimensions = 
                            pmain_hdr->number_of_dimensions;                 
      /* Number of Z dimension elements - "planes" */
      _pblank_info->main_hdr.z_dim = pmain_hdr->z_dim;                  
      /* Number of W dimension elements - axes */
      _pblank_info->main_hdr.w_dim = pmain_hdr->w_dim;
      /* Set number of "changing" elements - i.e. number of "axes" */
      _pblank_info->main_hdr.num_delta_elements = 
                            pmain_hdr->num_delta_elements;
      _pblank_info->main_hdr.delta_elements[0] = 
                            pmain_hdr->delta_elements[0];
    }
    
    /* Get number of "segments" */
    nSegs = (2 * _nAxes) - 1;
    
    /* Setup size info */
    tot_sino_size = _tot_Z * sino_size;
    /* Setup offset for delays, if needed */
    switch (_delays_usage) {
      case NO_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* No offset for delay sino volume */
        local_events[0] = PROMPTS;      /* Setup "event types" */
        local_events[1] = PROMPTS;      /*   "really" not used */
        break;
      case SUBTRACT_DELAYS:
      case SUBTRACT_GENERATED_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* Offset to "trues" (p-d) sino vol */
        local_events[0] = TRUES;        /* Setup "event types" */
        local_events[1] = TRUES;      /*   "really" not used */
        break;
      case SEPARATE_DELAYS:
      case SEPARATE_GENERATED_DELAYS:
      default:
        num_sinos = 2;                  /* "2" sino volumes */
        delay_offset = tot_sino_size;   /* Offset to delays sino volume */
        local_events[0] = PROMPTS;      /* Setup "event types" */
        local_events[1] = DELAYS;
        break;
    }
    /* Always do prompts and delays separate, regardless of "delays_usage" */
    if ((_output_mode != NormData) && !_limited_memory) {
      num_sinos = 2;                    /* "2" sino volumes */
      delay_offset = tot_sino_size;     /* Offset to delays sino volume */
    }
    /* Check to see if it's "singles" */
    if (_acq_mode == ACQ_SINGLES) {
      local_events[0] = SINGLES;        /* Setup "event types" */
      local_events[1] = SINGLES;        /*   "really" not used */
      /* If singles, ONLY "prompts" are needed */
      num_sinos = 1;                  /* Only "1" sino volume */
      delay_offset = 0;               /* No offset for delay sino volume */
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //tot_sinos = _gating_bins * num_sinos;     /* Get "total" sinos in ALL gates */
    tot_sinos = num_sinos;     /* Get "total" sinos in SINGLE gates */
    
    /* Count for crystal interference arrays */
    def_inter_cnt = _def_projs * _trans_crys_per_blk;
    study_inter_cnt = nprojs * _trans_crys_per_blk;
    
    /* Calculate count for transaxial pointer offset arrays */
    itmp = 2;
    crys_shft = 1;
    while (itmp < _crys_per_ring)  {
      itmp *= 2;      /* Get pwr of 2 crystal number */
      crys_shft++;     /*   and get number of shifts */
    }
    crys_pwr2 = itmp;                        /* Save the "offset" */
    crys_pwr2_sq = crys_pwr2 * crys_pwr2;    /* Get the square */
    
    /* Calculate count for axial pointer offset arrays */
    itmp = 2;
    axial_shft = 1;
    /* while (itmp < (_axial_crys * _axial_crys)) { */
    while (itmp < _axial_crys) { 
      itmp *= 2;         /* Get pwr of 2 crystal number */
      axial_shft++;       /*   and get the "shift" */
    }
    axial_pwr2 = itmp;                   /* Save the "offset" */
    axial_pwr2_sq = axial_pwr2 * axial_pwr2;     /* Get the square */
    axial_crys_sq = _axial_crys * _axial_crys;
    
    /* "Clear" the decay and gating factors */
    decay_factor = 1.0F;
    gating_factor = 1.0F;
    direct_corr = 1.0F;         /* "Direct" axis correction for different span/ring differences */
    
    /* Initialize component normalization data structure */
    Errflg = init_comp_norm_data(&comp_norm_data);
    if (Errflg) {
      sprintf(ErrBuf, " Error initializing component normalization data structure.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    
    /* Create component normalization data arrays */
    Errflg = create_comp_norm_data(&comp_norm_data);
    if (Errflg) {
      sprintf(ErrBuf, " Error creating component normalization data structure.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that DID get created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE);
    }
    
    /* Setup pointers to each of the component normalization data arrays */
      /* Axial ring histogram */
    axial_avg = comp_norm_data.axial_avg;
      /* Normalized axial ring histogram */
    faxial_avg = comp_norm_data.faxial_avg;
      /* Axial prompt histogram */
    axial_prompt = comp_norm_data.axial_prompt;
      /* Axial delay histogram */
    axial_delay = comp_norm_data.axial_delay;
      /* Axial delay/prompt ratio */
    axial_delay_prompt = comp_norm_data.axial_delay_prompt;
      /* Axial geometric prompt histogram */
    axial_geo_prompt = comp_norm_data.axial_geo_prompt;
      /* Axial geometric delay histogram */
    axial_geo_delay = comp_norm_data.axial_geo_delay;
      /* Axial geometric delay/prompt ratio */
    axial_geo_delay_prompt = comp_norm_data.axial_geo_delay_prompt;
      /* Normalized transaxial angle average */
    angle_avg = comp_norm_data.angle_avg;
      /* Transaxial prompt histogram */
    crys_inter_prompt = comp_norm_data.crys_inter_prompt;
      /* Transaxial delay histogram */
    crys_inter_delay = comp_norm_data.crys_inter_delay;
      /* Transaxial delay/prompt ratio */
    crys_inter_delay_prompt = comp_norm_data.crys_inter_delay_prompt;
      /* "float" crystal efficiency histogram */
    fcrys_hist = comp_norm_data.fcrys_hist;
      /* "float" axial crystal efficiency histogram */
    axial_crys_hist = comp_norm_data.axial_crys_hist;
      /* "float" transaxial crystal efficiency histogram */
    transaxial_crys_hist = comp_norm_data.transaxial_crys_hist;
      /* "float" block crystal efficiency histogram */
    blk_crys_hist = comp_norm_data.blk_crys_hist;
      /* "float" axial block crystal efficiency histogram */
    axial_blk_crys_hist = comp_norm_data.axial_blk_crys_hist;
      /* "float" transaxial block crystal efficiency histogram */
    transaxial_blk_crys_hist = comp_norm_data.transaxial_blk_crys_hist;
      /* "Average" sinogram */
    avg_sino = comp_norm_data.avg_sino;
    
    /* Clear axial ring histograms */
    for (i = 0; i < axial_crys_sq; i++) {
      axial_avg[i] = 0L;
      faxial_avg[i] = 0.0F;
      
      axial_prompt[i] = 0.0F;
      axial_delay[i] = 0.0F;
      axial_delay_prompt[i] = 0.0F;
      
      axial_geo_prompt[i] = 0L;
      axial_geo_delay[i] = 0L;
      axial_geo_delay_prompt[i] = 0.0F;
    }
    /* Clear transaxial prompt/delay histograms and ratio and crystal interference array */
    for (i = 0; i < def_inter_cnt; i++) {
      crys_inter_prompt[i] = 0.0F;
      crys_inter_delay[i] = 0.0F;
      crys_inter_delay_prompt[i] = 0.0F;
      crys_inter[i] = 0.0F;
    }
    /* Clear "float" crystal efficiency histogram */
    for (i = 0; i < tot_crys; i++) {
      fcrys_hist[i] = 0.0F;
    }
    
    /* Get pointer to starting sino */
    cur_sino = sino; 
         
    /* Clear crystal efficiencies for histogramming */
    eff_tot = 0;
    fzero(fcrys_hist, tot_crys);
    izero(crys_hist, tot_crys);
    
    /* Check for generating norm from debug component norm */
    if (_debug & DEBUG_INPUT_COMP_NORM) {
      /* Read in crystal efficiencies */
      /* Setup drive and directory */
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, "debug_crys_eff.dat");
      /* Open the file by just doing a read with "rrb" */
      fptr = fopen(str0, "rb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening crystal efficiency file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Reading debug crystal efficiency data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _axial_crys; i++) {
        /* Read each ring */
        rtn_cnt = fread(&crys_hist[i * _crys_per_ring], sizeof(int), 
                         _crys_per_ring, fptr);
        if (rtn_cnt <= 0) {
          sprintf(ErrBuf, "Error reading crystal efficiency file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          fclose(fptr);
          return(FAILURE);
        }
      }
      fclose(fptr);
      /* Get average crystal efficiency and "normalize" */
      ltmp = 0L;
      for (i = 0; i < tot_crys; i++) {
        ltmp += crys_hist[i];
      }
      rtmp = (float) ltmp / (float) tot_crys;
      if (rtmp <= 0.0F) rtmp = 1.0F;
      for (i = 0; i < tot_crys; i++) {
        fcrys_hist[i] = ((float) crys_hist[i] / rtmp);
      }
      
      /* Read in crystal axial geometric file */
      /* Setup drive and directory */
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, "debug_crys_axial_geo.dat");
      /* Open the file by just doing a read with "rb" */
      fptr = fopen(str0, "rb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening crystal axial geometric file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Reading debug crystal axial geometric data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      rtn_cnt = fread((char *) faxial_avg, sizeof(float), 
                       _tot_Z, fptr);
      if (rtn_cnt <= 0) {
        sprintf(ErrBuf, "Error reading crystal axial geometric file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
      
      /* Read in geometric correction file */
      /* Setup drive and directory */
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, "debug_geo.dat");
      /* Open the file by just doing a read with "rb" */
      fptr = fopen(str0, "rb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening debug geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE);
      }
      fprintf(stdout, "Reading debug geometric profile data - %s.\n", str0);
      rtn_cnt = fread((char *) crys_avg, sizeof(float), 
                       nprojs, fptr);
      if (rtn_cnt <= 0) {
        sprintf(ErrBuf, "Error reading debug geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
      
      /* Read in crystal interference pattern */
      /* Setup drive and directory */
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, "debug_crys_inter.dat");
      /* Open the file by just doing a read with "rb" */
      fptr = fopen(str0, "rb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening debug crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Reading debug crystal interference data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      rtn_cnt = fread((char *) crys_inter, sizeof(float), 
                       study_inter_cnt, fptr);
      if (rtn_cnt <= 0) {
        sprintf(ErrBuf, "Error reading debug crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
        
    } else {
    
      /* "Plane" source correction */
      sprintf(ErrBuf, "Calculating plane source correction.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    
      for (i = 0; i < nprojs; i++) {
        itmp = i - nprojs_d2;
        if (itmp < 0) itmp *= -1;
        rtmp = _radius * _radius;
        rtmp = rtmp / (_ptsrc_radius * _ptsrc_radius);
        rtmp *= (((float) sin(_PI * (float) itmp / (float) _crys_per_ring)) * 
                 ((float) sin(_PI * (float) itmp / (float) _crys_per_ring)));
        if (rtmp < 1.0) {
          rtmp = (float) sqrt(1.0F - rtmp); 
        } else {
          rtmp = 0.0F; 
        }
        pl_src[i] = rtmp;
      }
    
      /* Check for debug output */
      if (_debug & DEBUG_ROTATING_CORR) {
        /* Setup drive and directory */
        if (_local) {
            strcpy(str0, _ldrive);
            strcat(str0, _test_dir);
            strcat(str0, "pl_src.corr");
        } else {
            strcpy(str0, _base_output_filename);
            strcat(str0, "_pl_src.corr");
        }
        /* Open the file by just doing a write with "w+b" */
        fptr = fopen(str0, "wb");     /* Open the file */
        if (fptr == NULL) {                   /* A "real" problem now */
          sprintf(ErrBuf, "Error opening plane source correction file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE);
        }
        sprintf(ErrBuf, "Writing plane source correction data - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        
        rtn_cnt = fwrite((char *) pl_src, sizeof(float), nprojs, fptr);
        if (rtn_cnt != nprojs) {                   /* A "real" problem now */ 
          sprintf(ErrBuf, "Error writing plane source correction file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf); 
          fprintf(stderr, "%s\n", ErrBuf);
          fclose(fptr);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE); 
        }
        fclose(fptr);
      }
    
    
      /* Quick and dirty..., but works... */
      if (_norm_sino_in || _norm_list_done) {      /* Sinogram data */
        /* Check for internal listmode histogramming */
        if (_norm_list_done) {          /* Blank sinogram histogrammed internally */
          /* Set the input scale factor ("1.0") */
          frscale = 1.0F;
          /* Convert "int" sinogram to "float" sinogram */
          for (i = 0; i < _tot_Z; i++) {
            /* Get pointer to current sinograms */
            tmp_ptr = &sino[i * sino_size];
            ftmp_ptr = &fsino[i * sino_size];
            /* Do the plane source correction on ALL planes as they're converted */
            for (j = 0; j < nangs; j ++) {
              for (k = 0; k < nprojs; k++) {
                  *ftmp_ptr = pl_src[k] * (float) *tmp_ptr;
                  tmp_ptr++;
                  ftmp_ptr++;
              }
            }
          }
        } else {                        /* It's a blank sinogram input data set */
          /* Get the input scale factor */
          frscale = _plist_info->sub_hdr.scale_factor;
          /* Assume that we're doing ONLY a frame at a time. */
          /*   So, read a frame's worth of data from the input blank sinogram */
          for (i = 0; i < _tot_Z; i++) {
            /* Get pointer to current sinogram */
            ftmp_ptr = &fsino[i * sino_size];
            /* First read the current blank sinogram -- do the "float" */
            rtn_cnt = Data_Read(_plist_info, (char *) ftmp_ptr, 
                                PROC_FLOAT, sino_size);
            if (rtn_cnt != sino_size) {     /* Check for errors */
              ErrStr = Data_Error(_plist_info);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
              fprintf(stderr, "%s\n", ErrStr);
              /* Free any arrays that have been created */
              free_comp_norm_data(&comp_norm_data);
              return(FAILURE);
            }
            /* Check for a "norm" as an input */
            if (_plist_info->main_hdr.file_type == NormData) {
              /* "Invert" the norm to make a blank, no need for correcting to a "plane source" */
              for (j = 0; j < sino_size; j++) {
                rtmp = *ftmp_ptr;
                if (rtmp != 0.0F) {
                  rtmp = (1.0F / rtmp);
                } else {
                  rtmp = 1.0F;
                }
                *ftmp_ptr = rtmp;
                ftmp_ptr++;
              }
            } else {
              /* Do the plane source correction on ALL planes as they're read in */
              for (j = 0; j < nangs; j ++) {
                for (k = 0; k < nprojs; k++) {
                    *ftmp_ptr *= pl_src[k];
                    ftmp_ptr++;
                }
              }
            }
          }
        }
        if (TRUE) {            /* Begin first order axial component */
          /* "Blank" read in, compute first order axial component on each axis */
          sprintf(ErrBuf, " Calculating first order axial crystal components.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        
          /* Clear "average" sinogram */
          fzero(avg_sino, (2 * sino_size));
          /* Clear "axis" average */
          savg = 0.0F;
          for (j = 0; j < _nAxes; j++) {
            /* Clear "axis" count */
            scnts = 0.0F;
            /* Get offset into arrays */
            itmpA = del_z[j];
            for (k = 0; k < z_elems[j]; k++) {
              /* Set pointers to sinos */
              itmp = (itmpA + k) * sino_size;
              ftmp_ptr = &fsino[itmp];
              /* Clear counts */
              scnts_tmp = 0.0F;
              if (nprojs < pmain_hdr->default_projections) {
                for (l = 0; l < sino_size; l++) {
                  rtmp = *ftmp_ptr;
                  scnts_tmp += rtmp;
                  avg_sino[l] += rtmp;
                  ftmp_ptr++;
                }
              } else {
                /* Use ONLY the central (or outside) 1/2 of the sinogram space for the axial corrections */
                for (l = 0; l < nangs; l++) {
                  for (ii = 0; ii < nprojs; ii++) {
                    rtmp = *ftmp_ptr;
                    if ((ii >= nprojs_d4) && (ii <= (nprojs_d2 + nprojs_d4))) scnts_tmp += rtmp;
                    //if ((ii < nprojs_d4) || (ii > (nprojs_d2 + nprojs_d4))) scnts_tmp += rtmp;
                    avg_sino[(l * nprojs) + ii] += rtmp;
                    ftmp_ptr++;
                  }
                }
              }
              /* Get average per plane and save it */
              scnts_tmp = (scnts_tmp / (float) (nangs * (nprojs_d2 + 1)));
              faxial_avg[itmpA + k] = scnts_tmp;
              /* Add it to "axis" count */
              scnts += scnts_tmp;
            }
            /* Get average per "axis", add it "total" and "normalize" axis to average */
            scnts = (scnts / (float) z_elems[j]);
            savg += scnts;
            if (scnts != 0.0F) scnts = (1.0F / scnts);
            else scnts = 0.0F;
            for (k = 0; k < z_elems[j]; k++) {
              rtmp = faxial_avg[itmpA + k];
              rtmp *= scnts;
              /* "Fix" axial correction */
              if (rtmp != 0.0F) faxial_avg[itmpA + k] = rtmp;
              else faxial_avg[itmpA + k] = 0.0F;
            }
            /* Save current axis "count" */
            axial_prompt[itmpA] = scnts;
            /* Check for "negative" axis */
            if (j != 0) {
              /* Clear "axis" count */
              scnts = 0.0F;
              itmpA = del_z[j] + z_elems[j];
              for (k = 0; k < z_elems[j]; k++) {
                /* Set pointers to sinos */
                itmp = (itmpA + k) * sino_size;
                ftmp_ptr = &fsino[itmp];
                /* Clear counts */
                scnts_tmp = 0.0F;
                for (l = 0; l < sino_size; l++) {
                  rtmp = *ftmp_ptr;
                  scnts_tmp += rtmp;
                  avg_sino[l] += rtmp;
                  ftmp_ptr++;
                }
                /* Get average per plane and save it */
                scnts_tmp = (scnts_tmp / (float) sino_size);
                faxial_avg[itmpA + k] = scnts_tmp;
                /* Add it to "axis" count */
                scnts += scnts_tmp;
              }
              /* Get average per "axis", add it "total" and "normalize" axis to average */
              scnts = (scnts / (float) z_elems[j]);
              savg += scnts;
              if (scnts != 0.0F) scnts = (1.0F / scnts);
              else scnts = 0.0F;
              for (k = 0; k < z_elems[j]; k++) {
                rtmp = faxial_avg[itmpA + k];
                rtmp *= scnts;
                /* "Fix" axial correction */
                if (rtmp != 0.0F) faxial_avg[itmpA + k] = rtmp;
                else faxial_avg[itmpA + k] = 0.0F;
              }
              /* Save current axis "count" */
              axial_prompt[itmpA] = scnts;
            }
          }
          /* Get average across axes */
          savg = (savg / (float) ((2 * (_nAxes - 1)) + 1));
          /* "Normalize" across axes */
          for (j = 0; j < _nAxes; j++) {
            itmp = del_z[j];
            rtmp = axial_prompt[itmp] * savg;
            for (k = 0; k < z_elems[j]; k++) {
              if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
              else faxial_avg[itmp + k] = 0.0F;
            }
            /* Check for "negative" axis */
            if (j != 0) {
              itmp = del_z[j] + z_elems[j];
              rtmp = axial_prompt[itmp] * savg;
              for (k = 0; k < z_elems[j]; k++) {
                if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
                else faxial_avg[itmp + k] = 0.0F;
              }
            }
          }
        } else {                /* End "TRUE/FALSE" for first order axial component */
          /* Set axial ring histograms to "1" */
          for (i = 0; i < axial_crys_sq; i++) {
            axial_avg[i] = 1L;
            faxial_avg[i] = 1.0F;
          }
        }
        
        /* Check for using default geometric components */
        if (_debug & DEBUG_USE_DEF_GEO) {
          /* Get the default geometric profile for this model */
          for (i = 0; i < nprojs; i++) {
            crys_avg[i] = _pComp_Norm->geometric[i];
          }
          /* Get the default crystal interference patterns for this model */
          for (i = 0; i < study_inter_cnt; i++) {
            crys_inter[i] = _pComp_Norm->crystal_interference[i];
          }
        } else {
          /* First order axial correction completed, compute crystal interference and geometric corrections */
          sprintf(ErrBuf, " Calculating crystal interference components.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        
          /* Clear "average" sinogram */
          fzero(avg_sino, (2 * sino_size));
          for (j = 0; j < _nAxes; j++) {
            /* Get offset into arrays */
            itmpA = del_z[j];
            for (k = 0; k < z_elems[j]; k++) {
              /* Set pointers to sinos */
              itmp = (itmpA + k) * sino_size;
              ftmp_ptr = &fsino[itmp];
              /* Get axial correction */
              rtmp = faxial_avg[itmpA + k];
              if (rtmp != 0.0F) rtmp = (1.0F / rtmp);
              else rtmp = 0.0F;
              /* Include correction in average sinogram */
              for (l = 0; l < nangs; l++) {
                itmp = l * nprojs;
                for (ii = 0; ii < nprojs; ii++) {
                  avg_sino[itmp + ii] += (rtmp * ftmp_ptr[itmp + ii]);
                }
              }
            }
            /* Check for "negative" axis */
            if (j != 0) {
              /* Get offset into arrays */
              itmpA = del_z[j] + z_elems[j];
              for (k = 0; k < z_elems[j]; k++) {
                /* Set pointers to sinos */
                itmp = (itmpA + k) * sino_size;
                ftmp_ptr = &fsino[itmp];
                /* Get axial correction */
                rtmp = faxial_avg[itmpA + k];
                if (rtmp != 0.0F) rtmp = (1.0F / rtmp);
                else rtmp = 0.0F;
                /* Include correction in average sinogram */
                for (l = 0; l < nangs; l++) {
                  itmp = l * nprojs;
                  for (ii = 0; ii < nprojs; ii++) {
                    avg_sino[itmp + ii] += (rtmp * ftmp_ptr[itmp + ii]);
                  }
                }
              }
            }
          }
          /* Average sinogram is now complete - take "average" average across ALL planes */
          savg = (1.0F / (float) _tot_Z);
          /* Clear "average" profile */
          fzero(crys_avg, nprojs);
          /* "Normalize" average sinogram and get "average" geometric factor */
          for (j = 0; j < nangs; j++) {
            itmp = j * nprojs;
            for (k = 0; k < nprojs; k++) {
              avg_sino[itmp + k] *= savg;
              crys_avg[k] += avg_sino[itmp + k];
            }
          }
          /* Set average profile */
          savg = 1.0F / (float) nangs;
          for (j = 0; j < nprojs; j++) {
            rtmp = crys_avg[j] * savg;
            if (rtmp != 0.0F) crys_avg[j] = (1.0F / rtmp);
            else crys_avg[j] = 0.0F;
          }
          /* Clear crystal interference pattern */
          fzero(crys_inter, study_inter_cnt);
          /* Calculate the crystal interference pattern with the "average" geometric correction */
          for (i = 0; i < nangs; i++) {
            /* Get current "crystal" position in array */
            cur_view = (i % _trans_crys_per_blk) * nprojs;
            itmp = i * nprojs;
            for (j = 0; j < nprojs; j++) {
              crys_inter[cur_view + j] += (avg_sino[itmp + j] * crys_avg[j]);
            }
          }
          /* Make it the "average" */
          rtmp = (float) nangs / (float) _trans_crys_per_blk;
          for (i = 0; i < study_inter_cnt; i++) {
            crys_inter[i] = (crys_inter[i] / rtmp);
          }
        
          /* Get actual transaxial geometric correction */
          sprintf(ErrBuf, " Calculating crystal geometric component.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
    
          /* "Parallax" correction use it based on absorption */
          //sprintf(ErrBuf, "Calculating parallax correction.");
          //if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          //fprintf(stdout, "%s\n", ErrBuf);
          Setup_Model_Radial_Correction(_pModel, nprojs, pmain_hdr->lld, pmain_hdr->uld, 
                                        pl_src, FALSE, FALSE);
        
          /* Clear geometric profile */
          fzero(crys_avg, nprojs);
          for (i = 0; i < nangs; i++) {
            itmp = i * nprojs;
            /* Get current "crystal" position in array */
            cur_view = (i % _trans_crys_per_blk) * nprojs;
            for (j = 0; j < nprojs; j++) {
              if (crys_inter[cur_view + j] != 0.0F) {
                crys_avg[j] += (avg_sino[itmp + j] / crys_inter[cur_view + j]);
              } else {
                crys_avg[j] += 1.0F;
              }
            }
          }
          savg = 0.0;
          rtmp = (float) nangs;
          for (i = 0; i < nprojs; i++) {
            crys_avg[i] = (crys_avg[i] / rtmp);
            savg += crys_avg[i];
          }
          /* Find the average, i.e. "normalize" it */
          savg = (savg / (float) nprojs);
          for (i = 0; i < nprojs; i++) {
            crys_avg[i] = (crys_avg[i] / savg);
          }
        
        }   /* End of default geometric selection */
        
        /* Output crystal interference pattern, if needed */
        if (_crys_ptr != NULL) {
          sprintf(ErrBuf, "Writing crystal interference data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                           study_inter_cnt, _crys_ptr);
          if (rtn_cnt != study_inter_cnt) {
            sprintf(ErrBuf, "Error writing crystal interference file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
        }
        /* Check for output of geometric profile */
        if (_geom_ptr != NULL) {
          if (_log_ptr != NULL) {
            fprintf(_log_ptr, "Writing geometric profile data.\n");
          }
          fprintf(stdout, "Writing geometric profile data.\n");
          rtn_cnt = fwrite((char *) crys_avg, sizeof(float), 
                           nprojs, _geom_ptr);
          if (rtn_cnt != nprojs) {
            sprintf(ErrBuf, "Error writing geometric profile file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
        }
        
        /* Clear "average" sinogram */
        fzero(avg_sino, (2 * sino_size));
        /* Set it to "1.0" for ONLY 1/2 of the data */
        for (i = 0; i < nangs; i++) {
          for (j = nprojs_d4; j < (nprojs_d2 + nprojs_d4 + 1); j++) {
            avg_sino[(i * nprojs) + j] = 1.0F;
          }
        }
        
        /* Compute transaxial angle average for each plane */
        sprintf(ErrBuf, " Calculating transaxial angle average component.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        
        /* Clear transaxial angle average */
        fzero(angle_avg, _tot_Z);
        
        /* Compute transaxial angle correction for each plane */
        for (i = 0; i < _tot_Z; i++) {
          /* Get pointer to transaxial angle average for plane */
          itmp = i * nangs;
          /* Clear plane average */
          savg = 0.0F;
          /* Get pointer to sinogram */
          ftmp_ptr = &fsino[i * sino_size];
          /* Find average total for each projection angle */
          for (j = 0; j < nangs; j++) {
            /* Get current "crystal" position in array */
            cur_view = (j % _trans_crys_per_blk) * nprojs;
            angle_avg[itmp + j] = 0.0F;
            /* Get angular total */
            for (k = 0; k < nprojs; k++) {
              rtmp = crys_inter[cur_view + k] * crys_avg[k];
              if (rtmp != 0.0F) rtmp = (1.0F / rtmp);
              else rtmp = 0.0F;
              angle_avg[itmp + j] += (*ftmp_ptr * rtmp);
              ftmp_ptr++;
            }
            /* Add projection angle total to plane's */
            savg += angle_avg[itmp + j];
          }
          /* Take average */
          savg = (savg / (float) nangs);
          /* Normalize transaxial angle average */
          for (j = 0; j < nangs; j++) {
            if ((savg > 0.0F) && (angle_avg[itmp + j] > 0.0F)) angle_avg[itmp + j] = (angle_avg[itmp + j] / savg);
            else angle_avg[itmp + j] = 0.0F;
            angle_avg[itmp + j] = 1.0F;
          }
        }
        
        /* Compute actual axial component on each axis */
        sprintf(ErrBuf, " Calculating axial crystal components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        
        /* Clear axial component */
        fzero(faxial_avg, axial_crys_sq);
        /* Clear "axis" average */
        savg = 0.0F;
        for (j = 0; j < _nAxes; j++) {
          /* Clear "axis" count */
          scnts = 0.0F;
          /* Get offset into arrays */
          itmpA = del_z[j];
          for (k = 0; k < z_elems[j]; k++) {
            /* Set pointers to sinos */
            itmp = (itmpA + k) * sino_size;
            ftmp_ptr = &fsino[itmp];
            angle_ptr = &angle_avg[(itmpA + k) * nangs];
            /* Clear counts */
            scnts_tmp = 0.0F;
            for (l = 0; l < nangs; l++) {
              /* Get current "crystal" position in array */
              cur_view = (l % _trans_crys_per_blk) * nprojs;
              itmp = l * nprojs;
              for (ii = 0; ii < nprojs; ii++) {
                if (_debug & DEBUG_PRE_NORM) {
                  rtmp = 1.0F;  
                } else {
                  rtmp = crys_inter[cur_view + ii] * crys_avg[ii] * angle_ptr[l];
                  //if (rtmp != 0.0F) rtmp = ((1.0F / rtmp) * avg_sino[itmp + ii]);
                  //if (rtmp != 0.0F) rtmp = (1.0F / rtmp);
                  if (rtmp != 0.0F) rtmp = ((1.0F / rtmp) * avg_sino[itmp + ii]);
                  else rtmp = 0.0F;
                }
                scnts_tmp += (*ftmp_ptr * rtmp);
                ftmp_ptr++;
              }
            }
            /* Get average per plane and save it */
            scnts_tmp = (scnts_tmp / (float) sino_size);
            faxial_avg[itmpA + k] = scnts_tmp;
            /* Add it to "axis" count */
            scnts += scnts_tmp;
          }
          /* Get average per "axis", add it "total" and "normalize" axis to average */
          scnts = (scnts / (float) z_elems[j]);
          savg += scnts;
          if (scnts != 0.0F) scnts = (1.0F / scnts);
          else scnts = 0.0F;
          for (k = 0; k < z_elems[j]; k++) {
            rtmp = faxial_avg[itmpA + k];
            rtmp *= scnts;
            /* "Fix" axial correction */
            if (rtmp != 0.0F) faxial_avg[itmpA + k] = rtmp;
            else faxial_avg[itmpA + k] = 0.0F;
          }
          /* Save current axis "count" */
          axial_prompt[itmpA] = scnts;
          /* Check for "negative" axis */
          if (j != 0) {
            /* Clear "axis" count */
            scnts = 0.0F;
            itmpA = del_z[j] + z_elems[j];
            for (k = 0; k < z_elems[j]; k++) {
              /* Set pointers to sinos */
              itmp = (itmpA + k) * sino_size;
              ftmp_ptr = &fsino[itmp];
              angle_ptr = &angle_avg[(itmpA + k) * nangs];
              /* Clear counts */
              scnts_tmp = 0.0F;
              for (l = 0; l < nangs; l++) {
                /* Get current "crystal" position in array */
                cur_view = (l % _trans_crys_per_blk) * nprojs;
                itmp = l * nprojs;
                for (ii = 0; ii < nprojs; ii++) {
                  rtmp = crys_inter[cur_view + ii] * crys_avg[ii] * angle_ptr[l];
                  //if (rtmp != 0.0F) rtmp = ((1.0F / rtmp) * avg_sino[itmp + ii]);
                  //if (rtmp != 0.0F) rtmp = (1.0F / rtmp);
                  if (rtmp != 0.0F) rtmp = ((1.0F / rtmp) * avg_sino[itmp + ii]);
                  else rtmp = 0.0F;
                  scnts_tmp += (*ftmp_ptr * rtmp);
                  ftmp_ptr++;
                }
              }
              /* Get average per plane and save it */
              scnts_tmp = (scnts_tmp / (float) sino_size);
              faxial_avg[itmpA + k] = scnts_tmp;
              /* Add it to "axis" count */
              scnts += scnts_tmp;
            }
            /* Get average per "axis", add it "total" and "normalize" axis to average */
            scnts = (scnts / (float) z_elems[j]);
            savg += scnts;
            if (scnts != 0.0F) scnts = (1.0F / scnts);
            else scnts = 0.0F;
            for (k = 0; k < z_elems[j]; k++) {
              rtmp = faxial_avg[itmpA + k];
              rtmp *= scnts;
              /* "Fix" axial correction */
              if (rtmp != 0.0F) faxial_avg[itmpA + k] = rtmp;
              else faxial_avg[itmpA + k] = 0.0F;
            }
            /* Save current axis "count" */
            axial_prompt[itmpA] = scnts;
          }
        }
        /* Don't average across axes */
        //if (FALSE) {
          /* Get average across axes */
          savg = (savg / (float) ((2 * (_nAxes - 1)) + 1));
          /* "Normalize" across axes */
          for (j = 0; j < _nAxes; j++) {
            itmp = del_z[j];
            rtmp = axial_prompt[itmp] * savg;
            if (j == 0) direct_corr = rtmp;
            for (k = 0; k < z_elems[j]; k++) {
              if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
              else faxial_avg[itmp + k] = 0.0F;
            }
            /* Check for "negative" axis */
            if (j != 0) {
              itmp = del_z[j] + z_elems[j];
              rtmp = axial_prompt[itmp] * savg;
              for (k = 0; k < z_elems[j]; k++) {
                if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
                else faxial_avg[itmp + k] = 0.0F;
              }
            }
          }
        //} /* End of "don't average across axes */
        /* Invert "direct" axis correction */
        if (direct_corr > 0.0F) direct_corr = (1.0F / direct_corr);
        else direct_corr = 1.0F;
        
        /* Using the corrections, find the crystal efficiencies ONLY within a specific range */
        sprintf(ErrBuf, " Calculating crystal efficiencies.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        
        /* Clear efficiencies */
        fzero(fcrys_hist, tot_crys);
        izero(crys_hist, tot_crys);
        for (ay = 0; ay < _axial_crys; ay++) {
          ///* Use ONLY the "directs" for now */
          //by = ay;
         /* Use ALL, except for beyond ring difference */
         for (by = ay; by < _axial_crys; by++) {
         /* Do a "quick" check on the ring difference */
         itmp = ay - by;
         if (((_debug & DEBUG_DIRECT_EFF) && (itmp == 0)) || 
             (!(_debug & DEBUG_DIRECT_EFF) && ((itmp <= _max_rd) && (-itmp <= _max_rd)))) {
         //if ((itmp <= _max_rd) && (-itmp <= _max_rd)) {
         //if (itmp == 0) {
          for (ax = 0; ax < _crys_per_ring; ax++) {
            /* "Direct" axis needs to process ONLY a "single" set of transaxial LORs */
            if (ay == by) bx_start = ax;
            else bx_start = 0;
            for (bx = bx_start; bx < _crys_per_ring; bx++) {
              /* Do ONLY for "different" transaxial crystals */
              if (ax != bx) {
                r_theta = -1L;
                /* Get offsets */
                Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                         &calc_proj, &calc_theta, &calc_ring_diff);
                /* Sinogram position */
                itmp = calc_proj + nprojs_d2;
                if ((itmp >= 0) && (itmp < nprojs)) {
                  if ((calc_theta >= 0) && (calc_theta < nangs)) {
                    itmp += (calc_theta * nprojs);
                    r_theta = (int) itmp;
                  }
                }
                
                /* Use ONLY the projections within the cylinder for efficiencies */
                if (r_theta != -1) {
                  /* Get axial offset */
                  Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                  /* Get offset into axial plane histogram */
                  if ((ay - by) == calc_ring_diff) {
                    itmp = (ay << axial_shft) + by;
                    axial_offset = (ay * _axial_crys) + by;
                  } else {
                    itmp = (by << axial_shft) + ay;
                    axial_offset = (by * _axial_crys) + ay;
                  }
                  sino_ptr = sino_offset[itmp];         /* Get axial offset */
                  /* Get current "crystal" position in array */
                  //itmp = calc_proj + nprojs_d2;
                  /* Check for "valid" region in the sinogram */
                  //if (avg_sino[r_theta + itmp] <= 0.0F) sino_ptr = -1;
                  if (sino_ptr != -1) {
                    /* Get correction factor */
                    if (_debug & DEBUG_PRE_NORM) {
                      rtmp = 1.0F;  
                    } else { 
                      rtmp = faxial_avg[sino_ptr];
                    }
                    rtmp *= angle_avg[(sino_ptr * nangs) + calc_theta];
                    sino_ptr *= sino_size;
                    if ((sino_ptr >= 0) && (sino_ptr < tot_sino_size)) {
                      /* Get current "crystal" position in array */
                      itmp = calc_proj + nprojs_d2;
                      cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                      /* Get correction factor */
                      if (_debug & DEBUG_PRE_NORM) {
                        rtmp *= 1.0F;  
                      } else {
                        rtmp *= crys_avg[itmp] * crys_inter[cur_view + itmp];
                      }
                      /* Check for "full" crystal efficiency output */
                      if (_debug & DEBUG_FULL_CRYS_EFF) {
                        rtmp = 1.0F;
                      }
                      if (rtmp > 0.0F) rtmp = (fsino[sino_ptr + r_theta] / rtmp) * avg_sino[r_theta + itmp];
                      else rtmp = 0.0F;
                      /* Get efficiencies */
                      fcrys_hist[(ay * _crys_per_ring) + ax] += rtmp; 
                      fcrys_hist[(by * _crys_per_ring) + bx] += rtmp;
                      /* Get count of bins "used" */
                      //if (rtmp > 0.0F) {
                        crys_hist[(ay * _crys_per_ring) + ax]++; 
                        crys_hist[(by * _crys_per_ring) + bx]++;
                      //}
                    }
                  }
                }
              }
            }
          }
         }
         }
        }
        
      } else {  /* Listmode data */
      
        /* Output some info */
        sprintf(ErrBuf, "  Searching listmode data file for expected and actual scan count.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf); 
        fprintf(stdout, "%s\n", ErrBuf);
        /* Get the scan count information */
        Errflg = get_src_scan_count(_plist_info, &expected_scan_count, &actual_scan_count);
        if (Errflg) {
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE); 
        }
        /* Get time for histogramming */
        time(&t1);
        del_t = difftime(t1, t0);
        sprintf(ErrBuf, " Source scan count search time: %f secs.", del_t);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "\n%s\n", ErrBuf);
        /* Output some info */
        sprintf(ErrBuf, "  Expected scan count: %d   Actual scan count: %d.", 
                         expected_scan_count, actual_scan_count);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf); 
        fprintf(stdout, "%s\n", ErrBuf);
        /* Check for line or pt src norm */
        if (_src_type == TX_LineSrc) {
          /* Establish number of "scans" (i.e. "passes") per "correction" */
          scan_step = (2 * actual_scan_count) / min_scans;
          if (scan_step < 1) {
            sprintf(ErrBuf, "Error: Too few passes for component normalization - minimum of %d required.", 
                             min_scans);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE); 
          }
          /* Check for debug and > passes */
          if ((_debug & DEBUG_COMP_NORM) && (scan_step > MIN_PASSES_PER_CORR)) {
            scan_step = MIN_PASSES_PER_CORR;
          }
          /* Set number of passes per comp */
          pass_step = scan_step;
        } else {
          /* Establish number of scans per "correction" */
          scan_step = actual_scan_count / min_scans;
          if (scan_step < 1) {
            sprintf(ErrBuf, "Error: Too few scans for component normalization - minimum of %d required.", 
                             min_scans);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE); 
          }
          /* Check for debug and > passes */
          if ((_debug & DEBUG_COMP_NORM) && (scan_step > MIN_PASSES_PER_CORR)) {
            scan_step = MIN_PASSES_PER_CORR;
          }
          /* Set number of passes per comp */
          pass_step = 2 * scan_step;
        }
        /* Make sure listmode file is at beginning */
        ErrStr = Reset_List_Mode(_plist_info);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE);
        }
        /* Set listmode buffer reset */
        _listbuf_reset = TRUE;
    
        /* Set first component scan point - i.e. in "passes" */
        next_comp_pass = pass_step;
    
        /* Process list mode data into an "average" sinogram and "average" Michelogram */
    
        /* Get time for "next" histogramming */
        time(&t1);
    
        _tot_coins = 0L;
        local_coins = 0L;
        next_coins = 1000000L;
        eff_tot = 0;            /* Clear "bad" counts */
        sprintf(ErrBuf, "Starting histogramming.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        if (FALSE) {
        /* Get the axial component first... */
        sprintf(ErrBuf, "Processing listmode data file for axial crystal, crystal interference, and geometric components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        while (!get_event(_plist_info, phist_data)) {
          /* Check for "moving on" */
          if (_cur_pass > next_comp_pass) break;
          if (_hist_on) {
            skip_hist = DO_HIST;            /* Normally DO NOT skip histogramming */
            /* Get prompt or delay */
            prompt = _current_event;
        
            /* Get A detector from event */
            ax = _ax_crys;
            ay = _ay_crys;
        
            /* Get B detector from event */
            bx = _bx_crys;
            by = _by_crys;
            
            /* Do a "quick" check on the ring difference */
            itmp = ay - by;
            if ((itmp > _max_rd) || (-itmp > _max_rd)) skip_hist = SKIP_HIST;
        
            /* Skip histogramming if set */
            if (skip_hist != SKIP_HIST) {
              r_theta = -1L;
              /* Get offsets */
              Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                       &calc_proj, &calc_theta, &calc_ring_diff);
              /* Sinogram position */
              itmp = calc_proj + nprojs_d2;
              if ((itmp >= 0) && (itmp < nprojs)) {
                if ((calc_theta >= 0) && (calc_theta < nangs)) {
                  itmp += (calc_theta * nprojs);
                  r_theta = (int) itmp;
                }
              }
        
              if (r_theta >= sino_size) {
                sprintf(ErrBuf, "\nExceeded sino_size: %d.", r_theta);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              } else if (r_theta != -1) {
                /* Get axial offset */
                Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                /* Get offset into axial plane histogram */
                if ((ay - by) == calc_ring_diff) {
                  //axial_offset = (ay << axial_shft) + by;
                  axial_offset = (ay * _axial_crys) + by;
                } else {
                  //axial_offset = (by << axial_shft) + ay;
                  axial_offset = (by * _axial_crys) + ay;
                }
                //sino_ptr = sino_offset[itmp];         /* Get axial offset */
                sino_ptr = 0;                           /* ONLY a single sinogram plane */
                if (sino_ptr == -1) {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                } else if (sino_ptr >= _tot_Z) {
                  sprintf(ErrBuf, "\nExceeded _tot_Z: %d.", _tot_Z);
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                  skip_hist = SKIP_HIST;
                } else if (sino_ptr != -1) {
                  sino_ptr *= sino_size;
                  if ((sino_ptr < 0) || (sino_ptr >= tot_sino_size)) {
                    if (_log_ptr != NULL) {
                      fprintf(_log_ptr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                      (sino_ptr + r_theta), _tot_coins);
                      fprintf(_log_ptr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    }
                    fprintf(stderr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                    (sino_ptr + r_theta), _tot_coins);
                    fprintf(stderr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    skip_hist = SKIP_HIST;
                  }
        
                  itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                  itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                  /* Check for "true" or "scatter" */
                  if (skip_hist == DO_HIST) {
                    /* Get correction factor */
                    itmp = calc_proj + nprojs_d2;
                    /* Get current "crystal" position in array */
                    cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                    rtmp = pl_src[itmp];
                    //rtmp = pl_src[itmp] / (crys_avg[itmp] * crys_inter[cur_view + itmp]);
                    /* Check for prompt or delay */
                    if (prompt) {
                      /* Increment axial ring histogram */
                      axial_avg[axial_offset] += 1;
                      faxial_avg[axial_offset] += rtmp;
                      /* Increment average sinogram LOR */
                      fsino[sino_ptr + r_theta] += 1.0F;
                
                      _prompt_counter++;    /* Increment prompts or singles */
                      _true_counter++;      /* Increment trues count */
                    } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                      /* Decrement axial ring histogram */
                      axial_avg[axial_offset] -= 1;
                      faxial_avg[axial_offset] -= rtmp;
                      /* Delays are ALWAYS subtracted for component norm */
                      fsino[sino_ptr + r_theta] -= 1.0F;
                
                      _delay_counter++;     /* Increment delays count */
                      _true_counter--;      /* Decrement trues count */
                    } else {
                      _unhist_delay_counter++;     /* Increment delays count */
                    }
                  }
                  /* Get total coincidences... */
                  _tot_coins++;
                  local_coins++;
                  if (next_coins <= local_coins) {
                    /* Get time for histogramming */
                    time(&t2);
                    del_t = difftime(t2, t1);
                    rtmp = (float) local_coins / (float) del_t;
                    fprintf(stdout, "Total events: %10I64d  at time %8.1f secs (processing %7d/sec).\r", 
                                     _tot_coins, 
                                     ((float) _elapsed_time / _time_ticks), (int) rtmp);
                    next_coins += 1000000L;
                  }
                } else {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  } else {
                    _unhist_delay_counter++;     /* Increment delays count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                }
              } else {
                /* Check for prompt or delay */
                if (prompt) {
                  _unhist_prompt_counter++;    /* Increment prompts or singles */
                  _unhist_true_counter++;      /* Increment trues count */
                } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                  _unhist_delay_counter++;     /* Increment delays count */
                  _unhist_true_counter--;      /* Decrement trues count */
                } else {
                  _unhist_delay_counter++;     /* Increment delays count */
                }
                _skip_counter++;                  /* Increment skip counter */
              }
            } else {
              /* Check for prompt or delay */
              if (prompt) {
                _unhist_prompt_counter++;    /* Increment prompts or singles */
                _unhist_true_counter++;      /* Increment trues count */
              } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                _unhist_delay_counter++;     /* Increment delays count */
                _unhist_true_counter--;      /* Decrement trues count */
              } else {
                _unhist_delay_counter++;     /* Increment delays count */
              }
              _skip_counter++;                    /* Increment skip counter */
            }
          } else {
            /* Check for prompt or delay */
            if (prompt) {
              _unhist_prompt_counter++;    /* Increment prompts or singles */
              _unhist_true_counter++;      /* Increment trues count */
            } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
              _unhist_delay_counter++;     /* Increment delays count */
              _unhist_true_counter--;      /* Decrement trues count */
            } else {
              _unhist_delay_counter++;     /* Increment delays count */
            }
            _skip_counter++;                    /* Increment skip counter */
          }
          if (_debug_ptr && (_debug & DEBUG_TIME) && (_tot_coins > 2048000L)) break;
        }

        /* Get time for histogramming */
        time(&t2);
        del_t = difftime(t2, t1);
        sprintf(ErrBuf, " Axial crystal component histogramming time: %f secs.", del_t);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "\n%s\n", ErrBuf);
    
        sprintf(ErrBuf, " Calculating axial crystal components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Get average axial plane efficiency */
        rtmp = 0.0F;
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            rtmp += faxial_avg[itmp];
          }
        }
        rtmp = (rtmp / (float) (_axial_crys * _axial_crys));
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            faxial_avg[itmp] = (faxial_avg[itmp] / rtmp);
            if (faxial_avg[itmp] <= MIN_NORM) faxial_avg[itmp] = 1.0F;
          }
        }
    
        /* Norm as "component"-based */
        sprintf(ErrBuf, "Calculating crystal interference and geometric components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        /* "Correct" sinogram with rotating source to "plane" source correction */
        sprintf(ErrBuf, " Correct sinogram for rotating source and compute average.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Clear "average" profile */
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = 0.0F;
        }
        /* Find average profile */
        for (i = 0; i < nangs; i++) {
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            fsino[itmp + j] *= pl_src[j];
            crys_avg[j] += fsino[itmp + j];
          }
        }
        rtmp = (float) nangs;
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = (crys_avg[i] / rtmp);
        }
        /* Find "average" sinogram */
        ftmp_ptr = &fsino[sino_size];
        for (i = 0; i < nangs; i++) {
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            if (crys_avg[j] != 0.0F) {
              ftmp_ptr[itmp + j] = (fsino[itmp + j] / crys_avg[j]);
            } else {
              ftmp_ptr[itmp + j] = 1.0F;
            }
          }
        }
    
        /* Calculate the crystal interference pattern and average */
        for (i = 0; i < nangs; i++) {
          /* Get current "crystal" position in array */
          cur_view = (i % _trans_crys_per_blk) * nprojs;
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            crys_inter[cur_view + j] += ftmp_ptr[itmp + j];
          }
        }
        /* Make it the "average" */
        rtmp = (float) nangs / (float) _trans_crys_per_blk;
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter[i] = (crys_inter[i] / rtmp);
        }
    
        /* Correct "average" sinogram for crystal interference pattern and 
             calculate correction for geometry */
        sprintf(ErrBuf, "Calculating geometric correction.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Clear geometric profile */
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = 0.0F;
        }
        for (i = 0; i < nangs; i++) {
          itmp = i * nprojs;
          /* Get current "crystal" position in array */
          cur_view = (i % _trans_crys_per_blk) * nprojs;
          for (j = 0; j < nprojs; j++) {
            if (crys_inter[cur_view + j] != 0.0F) {
              crys_avg[j] += (fsino[itmp + j] / crys_inter[cur_view + j]);
            } else {
              crys_avg[j] += 1.0F;
            }
          }
        }
        savg = 0.0;
        rtmp = (float) nangs;
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = (crys_avg[i] / rtmp);
          savg += crys_avg[i];
        }
        /* Find the average */
        savg = (savg / (float) nprojs);
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = (crys_avg[i] / savg);
        }
    
        }   /* End of "FALSE" */
    
    
        if (FALSE) {
        /* Get time for "next" histogramming */
        time(&t1);
        local_coins = 0L;
        next_coins = 1000000L;
    
        /* Set next component scan point - i.e. in "passes" */
        //next_comp_pass += pass_step;
        
        /* Get the delay/prompt component with the above... */
        sprintf(ErrBuf, "Continue processing listmode data file for delay/prompt components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        while (!get_event(_plist_info, phist_data)) {
          /* Check for "moving on" */
          if (_cur_pass > next_comp_pass) break;
          if (_hist_on) {
            skip_hist = DO_HIST;            /* Normally DO NOT skip histogramming */
            /* Get prompt or delay */
            prompt = _current_event;
        
            /* Get A detector from event */
            ax = _ax_crys;
            ay = _ay_crys;
        
            /* Get B detector from event */
            bx = _bx_crys;
            by = _by_crys;
            
            /* Do a "quick" check on the ring difference */
            itmp = ay - by;
            if ((itmp > _max_rd) || (-itmp > _max_rd)) skip_hist = SKIP_HIST;
            r_theta = -1L;
            /* Get offsets */
            Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                     &calc_proj, &calc_theta, &calc_ring_diff);
            /* Sinogram position */
            itmp = calc_proj + nprojs_d2;
            if ((itmp >= 0) && (itmp < nprojs)) {
              if ((calc_theta >= 0) && (calc_theta < nangs)) {
                itmp += (calc_theta * nprojs);
                r_theta = (int) itmp;
              }
            }
        
            if (r_theta >= sino_size) {
              sprintf(ErrBuf, "\nExceeded sino_size: %d.", r_theta);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
            } else if (r_theta != -1) {
              /* Get the axial "geometric" SSRB plane */
              ssrb_pl = ay + by;
        
              /* Skip histogramming if set */
              //if (skip_hist != SKIP_HIST) {
                /* Get axial offset */
                Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                /* Get offset into axial plane histogram */
                if ((ay - by) == calc_ring_diff) {
                  itmp = (ay << axial_shft) + by;
                  axial_offset = (ay * _axial_crys) + by;
                } else {
                  itmp = (by << axial_shft) + ay;
                  axial_offset = (by * _axial_crys) + ay;
                }
                /* Increment axial geometric histograms */
                if (prompt) {
                  axial_geo_prompt[ssrb_pl]++;
                  //axial_geo_prompt[axial_offset]++;
                } else {
                  axial_geo_delay[ssrb_pl]++;
                  //axial_geo_delay[axial_offset]++;
                }
                sino_ptr = sino_offset[itmp];         /* Get axial offset */
                //sino_ptr = 0;                           /* ONLY a single sinogram plane */
                if (sino_ptr == -1) {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                } else if (sino_ptr >= _tot_Z) {
                  sprintf(ErrBuf, "\nExceeded _tot_Z: %d.", _tot_Z);
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                  skip_hist = SKIP_HIST;
                } else if (sino_ptr != -1) {
                  //sino_ptr *= sino_size;
                  if ((sino_ptr < 0) || (sino_ptr >= _tot_Z)) {
                    if (_log_ptr != NULL) {
                      fprintf(_log_ptr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                      (sino_ptr + r_theta), _tot_coins);
                      fprintf(_log_ptr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    }
                    fprintf(stderr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                    (sino_ptr + r_theta), _tot_coins);
                    fprintf(stderr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    skip_hist = SKIP_HIST;
                  }
        
                  itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                  itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                  /* Check for "true" or "scatter" */
                  if (skip_hist == DO_HIST) {
                    /* Get correction factor */
                    itmp = calc_proj + nprojs_d2;
                    /* Get current "crystal" position in array */
                    cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                    rtmp = 1.0F;
                    //rtmp = 1.0F / faxial_avg[sino_ptr];
                    //rtmp = pl_src[itmp];
                    //rtmp = pl_src[itmp] / (crys_avg[itmp] * crys_inter[cur_view + itmp]);
                    /* Get components correction */
                    //rtmp = pl_src[itmp] / 
                    //       (crys_avg[itmp] * crys_inter[cur_view + itmp] * 
                    //        faxial_avg[axial_offset]);
                    /* Check for prompt or delay */
                    if (prompt) {
                      /* Increment axial/transaxial prompt histogram */
                      axial_prompt[sino_ptr] += rtmp;
                      crys_inter_prompt[cur_view + itmp] += rtmp;
                    } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                      /* Increment axial/transaxial delay histogram */
                      axial_delay[sino_ptr] += rtmp;
                      crys_inter_delay[cur_view + itmp] += rtmp;
                    } else {
                      _unhist_delay_counter++;     /* Increment delays count */
                    }
                  }
                  /* Get total coincidences... */
                  _tot_coins++;
                  local_coins++;
                  if (next_coins <= local_coins) {
                    /* Get time for histogramming */
                    time(&t2);
                    del_t = difftime(t2, t1);
                    rtmp = (float) local_coins / (float) del_t;
                    fprintf(stdout, "Total events: %10I64d  at time %8.1f secs (processing %7d/sec).\r", 
                                     _tot_coins, 
                                     ((float) _elapsed_time / _time_ticks), (int) rtmp);
                    next_coins += 1000000L;
                  }
                } else {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  } else {
                    _unhist_delay_counter++;     /* Increment delays count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                }
              //} else {
              //  /* Check for prompt or delay */
              //  if (prompt) {
              //    _unhist_prompt_counter++;    /* Increment prompts or singles */
              //    _unhist_true_counter++;      /* Increment trues count */
              //  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
              //    _unhist_delay_counter++;     /* Increment delays count */
              //    _unhist_true_counter--;      /* Decrement trues count */
              //  } else {
              //    _unhist_delay_counter++;     /* Increment delays count */
              //  }
              //  _skip_counter++;                  /* Increment skip counter */
              //}
            } else {
              /* Check for prompt or delay */
              if (prompt) {
                _unhist_prompt_counter++;    /* Increment prompts or singles */
                _unhist_true_counter++;      /* Increment trues count */
              } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                _unhist_delay_counter++;     /* Increment delays count */
                _unhist_true_counter--;      /* Decrement trues count */
              } else {
                _unhist_delay_counter++;     /* Increment delays count */
              }
              _skip_counter++;                    /* Increment skip counter */
            }
          } else {
            /* Check for prompt or delay */
            if (prompt) {
              _unhist_prompt_counter++;    /* Increment prompts or singles */
              _unhist_true_counter++;      /* Increment trues count */
            } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
              _unhist_delay_counter++;     /* Increment delays count */
              _unhist_true_counter--;      /* Decrement trues count */
            } else {
              _unhist_delay_counter++;     /* Increment delays count */
            }
            _skip_counter++;                    /* Increment skip counter */
          }
          if (_debug_ptr && (_debug & DEBUG_TIME) && (_tot_coins > 2048000L)) break;
        }

        /* Get time for histogramming */
        time(&t2);
        del_t = difftime(t2, t1);
        sprintf(ErrBuf, " Axial/transaxial prompt/delay component histogramming time: %f secs.", del_t);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "\n%s\n", ErrBuf);
    
        sprintf(ErrBuf, " Calculating axial/transaxial prompt/delay components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        /* Clear axial geometric profile and count */
        for (i = 0; i < MAX_PLANES; i++) {
          axial_geo[i] = 0.0F;
          pl_cnt[i] = 0.0F;
        }
        /* Find axial geometric ratio with plane sensitivity correction */
        /*
        itmp = 0;
        savg = 0.0F;
        for (i = 0; i < axial_crys_sq; i++) {
          if (axial_geo_prompt[i] != 0L) {
            rtmp = (float) axial_geo_delay[i] / (float) axial_geo_prompt[i];
          } else rtmp = 0.0F;
          axial_geo_delay_prompt[i] = rtmp;
        }
        /* Ratio's completed, get SSRB plane total */
        /*
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            ssrb_pl = i + j;
            itmp = (i * _axial_crys) + j;
            axial_geo[ssrb_pl] += axial_geo_delay_prompt[itmp];
          }
        }
        */
        /* Correct axial geometric ratio for plane sensitivity correction */
        /*
        itmp = 0;
        savg = 0.0F;
        for (i = 0; i < _max_Z; i++) {
          if (i < _axial_crys) itmp++;
          else itmp--;
          axial_geo[i] = (axial_geo[i] / (float) itmp);
          savg += axial_geo[i];
        }
        savg = (savg / (float) _max_Z);
        */
        /*
        for (i = 0; i < _max_Z; i++) {
          if (savg != 0L) {
            axial_geo_delay_prompt[i] = (axial_geo_delay_prompt[i] / savg);
          } else axial_geo_delay_prompt[i] = 1.0F;
        }
        */
        /* Ratio's completed, get SSRB plane total */
        for (i = 0; i < _max_Z; i++) {
          if (axial_geo_prompt[i] != 0L) {
            rtmp = (float) axial_geo_delay[i] / (float) axial_geo_prompt[i];
          } else rtmp = 0.0F;
          //if (i < _axial_crys) itmp++;
          //else itmp--;
          //axial_geo_delay_prompt[i] = rtmp / (float) itmp;
          axial_geo_delay_prompt[i] = rtmp;
          axial_geo[i] = axial_geo_delay_prompt[i];
          savg += axial_geo_delay_prompt[i];
        }
        /* "Smooth" the geometric and correct for it */
        for (i = 0; i < NUM_D_PR_SMOOTH; i++) {
          convolve(axial_geo, axial_geo, _max_Z, BoxCar, -1);
        }
        savg = 0.0F;
        for (i = 0; i < _max_Z; i++) {
          if (axial_geo[i] != 0.0F) axial_geo_delay_prompt[i] = (axial_geo_delay_prompt[i] / axial_geo[i]);
          else axial_geo_delay_prompt[i] = 1.0F;
          savg += axial_geo_delay_prompt[i];
        }
    
        /* Find average and "normalize" */
        savg = (savg / (float) _max_Z);
        for (i = 0; i < _max_Z; i++) {
          if (savg != 0L) {
            axial_geo_delay_prompt[i] = (axial_geo_delay_prompt[i] / savg);
          } else axial_geo_delay_prompt[i] = 1.0F;
        }
    
        /* Output prompt/delay axial geometric component, if needed */
        if (_debug & DEBUG_COMP_NORM) {
          /* Setup drive and directory */
          if (_local) {
              strcpy(str0, _ldrive);
              strcat(str0, _test_dir);
              strcat(str0, "debug_crys_delay_prompt_axial_geo.dat");
          } else {
              strcpy(str0, _base_output_filename);
              strcat(str0, "_crys_delay_prompt_axial_geo.dat");
          }
          /* Open the file by just doing a write with "wb" */
          fptr = fopen(str0, "wb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening debug crystal delay/prompt axial geometric file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE); 
          }
          sprintf(ErrBuf, "Writing debug crystal delay/prompt axial geometric data - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fwrite((char *) axial_geo_delay_prompt, sizeof(float), 
                           _max_Z, fptr);
          if (rtn_cnt != _max_Z) {
            sprintf(ErrBuf, "Error writing debug crystal delay_prompt axial geometric file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            fclose(fptr);
            return(FAILURE);
          }
          fclose(fptr);
        }
    
        /* "Invert" the geometric correction */
        /*
        for (i = 0; i < _max_Z; i++) {
          rtmp = axial_geo_delay_prompt[i];
          if (rtmp != 0.0F) axial_geo_delay_prompt[i] = (1.0F / rtmp);
          else axial_geo_delay_prompt[i] = 1.0F;
        }
        */
    
    
        /* Clear axial geometric profile and count */
        for (i = 0; i < MAX_PLANES; i++) {
          axial_geo[i] = 0.0F;
          pl_cnt[i] = 0.0F;
        }
        /* Get average axial plane efficiency PER axis */
        savg = 0.0F;
        for (i = 0; i < _nAxes; i++) {
          scnts = 0.0F;
          ftmp_ptr = &axial_delay_prompt[del_z[i]];
          /* Get plane offset in axis */
          del_off = ((_max_Z - z_elems[i]) / 2);
          for (j = 0; j < z_elems[i]; j++) {
            itmp = del_z[i] + j;
            if ((axial_prompt[itmp] == 0.0F) || (axial_delay[itmp] == 0.0F)) {
              ftmp_ptr[j] = 1.0F;
            } else {
              //ftmp_ptr[itmp] = (float) axial_delay[itmp] / (float) axial_prompt[itmp];
              ftmp_ptr[j] = axial_delay[itmp] / axial_prompt[itmp];
            }
            /* Correct for "geometric" */
            //ftmp_ptr[j] *= axial_geo_delay_prompt[del_off + j];
            scnts += ftmp_ptr[j];
            axial_geo[j] = ftmp_ptr[j];
          }
          /* Find "geometric", "smooth", and correct */
          if (z_elems[i] > 3) {
            for (j = 0; j < NUM_D_PR_SMOOTH; j++) {
              convolve(axial_geo, axial_geo, z_elems[i], BoxCar, -1);
            }
            scnts = 0.0F;
            for (j = 0; j < z_elems[i]; j++) {
              if (axial_geo[j] != 0.0F) ftmp_ptr[j] = (ftmp_ptr[j] / axial_geo[j]);
              else ftmp_ptr[j] = 1.0F;
              scnts += ftmp_ptr[j];
            }
          }
          /* Correct for the overall axial geometric component, if needed */
          if (_model != RODENT) {
            scnts = 0.0F;
            for (j = 0; j < z_elems[i]; j++) {
                rtmp = axial_geo_delay_prompt[del_off + j];
                if (rtmp != 0.0F) ftmp_ptr[j] = (ftmp_ptr[j] / rtmp);
                else ftmp_ptr[j] = 1.0F;
                scnts += ftmp_ptr[j];
            }
          }
          /* Get axis average and "normalize" */
          if (scnts != 0.0F) rtmp = ((float) z_elems[i] / scnts);
          else rtmp = 1.0F;
          scnts = 0.0F;
          for (j = 0; j < z_elems[i]; j++) {
            ftmp_ptr[j] *= rtmp;
            if (ftmp_ptr[j] <= MIN_NORM) ftmp_ptr[j] = 1.0F;
            scnts += ftmp_ptr[j];
          }
          savg += (scnts / (float) z_elems[i]);
          /* Check for "negative" axis */
          if (i != 0) {
            scnts = 0.0F;
            ftmp_ptr = &axial_delay_prompt[del_z[i] + z_elems[i]];
            for (j = 0; j < z_elems[i]; j++) {
              itmp = del_z[i] + z_elems[i] + j;
              if ((axial_prompt[itmp] == 0.0F) || (axial_delay[itmp] == 0.0F)) {
                ftmp_ptr[j] = 1.0F;
              } else {
                //ftmp_ptr[itmp] = (float) axial_delay[itmp] / (float) axial_prompt[itmp];
                ftmp_ptr[j] = axial_delay[itmp] / axial_prompt[itmp];
              }
              /* Correct for "geometric" */
              //ftmp_ptr[j] *= axial_geo_delay_prompt[del_off + j];
              scnts += ftmp_ptr[j];
              axial_geo[j] = ftmp_ptr[j];
            }
            /* Find "geometric", "smooth", and correct */
            if (z_elems[i] > 3) {
              for (j = 0; j < NUM_D_PR_SMOOTH; j++) {
                convolve(axial_geo, axial_geo, z_elems[i], BoxCar, -1);
              }
              scnts = 0.0F;
              for (j = 0; j < z_elems[i]; j++) {
                if (axial_geo[j] != 0.0F) ftmp_ptr[j] = (ftmp_ptr[j] / axial_geo[j]);
                else ftmp_ptr[j] = 1.0F;
                scnts += ftmp_ptr[j];
              }
            }
            /* Correct for the overall axial geometric component, if needed */
            if (_model != RODENT) {
              scnts = 0.0F;
              for (j = 0; j < z_elems[i]; j++) {
                  rtmp = axial_geo_delay_prompt[del_off + j];
                  if (rtmp != 0.0F) ftmp_ptr[j] = (ftmp_ptr[j] / rtmp);
                  else ftmp_ptr[j] = 1.0F;
                  scnts += ftmp_ptr[j];
              }
            }
            /* Get axis average and "normalize" */
            if (scnts != 0.0F) rtmp = ((float) z_elems[i] / scnts);
            else rtmp = 1.0F;
            scnts = 0.0F;
            for (j = 0; j < z_elems[i]; j++) {
              ftmp_ptr[j] *= rtmp;
              if (ftmp_ptr[j] <= MIN_NORM) ftmp_ptr[j] = 1.0F;
              scnts += ftmp_ptr[j];
            }
            savg += (scnts / (float) z_elems[i]);
          }
        }
        itmp = (2 * (_nAxes - 1)) + 1;
        if (savg != 0.0F) savg = ((float) itmp / savg);
        else savg = 1.0F;
        ftmp_ptr = axial_delay_prompt;
        for (i = 0; i < _tot_Z; i++) {
          *ftmp_ptr *= savg;
          if (*ftmp_ptr <= MIN_NORM) *ftmp_ptr = 1.0F;
          ftmp_ptr++;
        }
        /* Need to "smooth" axial and then divide by "smoothed" version for each axis??? */
        
        //}       // End of FALSE for delay/prompt comps
    
        if (FALSE) {
        /* Get axial delay/prompt ratio */
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            if ((axial_prompt[itmp] == 0L) || (axial_delay[itmp] == 0L)) {
              axial_delay_prompt[itmp] = 1.0F;
            } else {
              //axial_delay_prompt[itmp] = (float) axial_delay[itmp] / (float) axial_prompt[itmp];
              axial_delay_prompt[itmp] = axial_delay[itmp] / axial_prompt[itmp];
            }
          }
        }
        /* Get axial geometric profile */
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            ssrb_pl = i + j;
            axial_geo[ssrb_pl] += axial_delay_prompt[itmp];
            pl_cnt[ssrb_pl] += 1.0F;
          }
        }
        /* "Fix" axial geometric profile */
        for (i = 0; i < _max_Z; i++) {
          if (pl_cnt[i] == 0.0F) axial_geo[i] = 1.0F;
          else axial_geo[i] = (axial_geo[i] / pl_cnt[i]);
        }
        /* Remove axial geometric profile and get average */
        rtmp = 0.0F;
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            ssrb_pl = i + j;
            axial_delay_prompt[itmp] = (axial_delay_prompt[itmp] / axial_geo[ssrb_pl]);
            rtmp += axial_delay_prompt[itmp];
          }
        }
        rtmp = (rtmp / (float) axial_crys_sq);
        for (i = 0; i < axial_crys_sq; i++) {
          axial_delay_prompt[i] = (axial_delay_prompt[i] / rtmp);
        }   
        } /* End of FALSE */
    
    
        /* Get transaxial delay/prompt ratio */
        for (i = 0; i < _trans_crys_per_blk; i++) {
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            if ((crys_inter_prompt[itmp] == 0L) || (crys_inter_delay[itmp] == 0L)) {
              crys_inter_delay_prompt[itmp] = 1.0F;
            } else {
              //crys_inter_delay_prompt[itmp] = (float) crys_inter_delay[itmp] / 
              //                                (float) crys_inter_prompt[itmp];
              crys_inter_delay_prompt[itmp] = crys_inter_delay[itmp] / 
                                              crys_inter_prompt[itmp];
            }
            itmp++;
          }
        }
        /* Clear geometric profile */
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = 0.0F;
        }
        /* Get delay/prompt geometric profile */
        for (i = 0; i < _trans_crys_per_blk; i++) {
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            crys_avg[j] += crys_inter_delay_prompt[itmp + j];
          }
        }
        rtmp = (float) _trans_crys_per_blk;
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = (crys_avg[i] / rtmp);
        }
        /* Remove delay_prompt geometric profile and find "average" value */
        rtmp = 0.0F;
        for (i = 0; i < _trans_crys_per_blk; i++) {
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            crys_inter_delay_prompt[itmp + j] = (crys_inter_delay_prompt[itmp + j] / crys_avg[j]);
            rtmp += crys_inter_delay_prompt[itmp + j];
          }
        }
        rtmp = (rtmp / (float) study_inter_cnt);
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter_delay_prompt[i] = (crys_inter_delay_prompt[i] / rtmp);
          //if (crys_inter_delay_prompt[i] <= MIN_NORM) crys_inter_delay_prompt[i] = 1.0F;
        }
    
        /* Output prompt/delay axial and crystal interference components, if needed */
        if (_debug & DEBUG_COMP_NORM) {
          /* Setup drive and directory */
          if (_local) {
              strcpy(str0, _ldrive);
              strcat(str0, _test_dir);
              strcat(str0, "debug_crys_delay_prompt_axial.dat");
          } else {
              strcpy(str0, _base_output_filename);
              strcat(str0, "_crys_delay_prompt_axial.dat");
          }
          /* Open the file by just doing a write with "wb" */
          fptr = fopen(str0, "wb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening debug crystal delay/prompt axial file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE); 
          }
          sprintf(ErrBuf, "Writing debug crystal delay/prompt axial data - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fwrite((char *) axial_delay_prompt, sizeof(float), 
                           _tot_Z, fptr);
          if (rtn_cnt != _tot_Z) {
            sprintf(ErrBuf, "Error writing debug crystal delay_prompt axial file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            fclose(fptr);
            return(FAILURE);
          }
          fclose(fptr);
          /* Setup drive and directory */
          if (_local) {
              strcpy(str0, _ldrive);
              strcat(str0, _test_dir);
              strcat(str0, "debug_crys_delay_prompt_inter.dat");
          } else {
              strcpy(str0, _base_output_filename);
              strcat(str0, "_crys_delay_prompt_inter.dat");
          }
          /* Open the file by just doing a write with "wb" */
          fptr = fopen(str0, "wb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening debug crystal delay/prompt interference file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE); 
          }
          sprintf(ErrBuf, "Writing debug crystal delay/prompt interference data - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fwrite((char *) crys_inter_delay_prompt, sizeof(float), 
                           study_inter_cnt, fptr);
          if (rtn_cnt != study_inter_cnt) {
            sprintf(ErrBuf, "Error writing debug crystal delay_prompt interference file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
          fclose(fptr);
        }
        }         // End of FALSE pre-comps
        ///*
        for (i = 0; i < axial_crys_sq; i++) {
          axial_delay_prompt[i] = 1.0F;
        }
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter_delay_prompt[i] = 1.0F;
        }
        //*/
        /* Let's stop early to get a look at this data */
        /* Free any arrays that have been created */
        //free_comp_norm_data(&comp_norm_data);
        //return(SUCCESS);
    
        if (FALSE) {
        /* Get time for "next" histogramming */
        time(&t1);
        local_coins = 0L;
        next_coins = 1000000L;
        /* Continue through the listmode data and get the axial crystal components */
        /* Clear "average" float sinogram */
        for (i = 0; i < sino_size; i++) {
          fsino[i] = 0.0F;
        }
        /* Clear axial ring histogram */
        for (i = 0; i < axial_pwr2_sq; i++) {
          axial_avg[i] = 0L;
          faxial_avg[i] = 0.0F;
        }
        /* Get the axial component first... */
        sprintf(ErrBuf, "Continue processing listmode data file for axial crystal components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        /* Set next component scan point - i.e. in "passes" */
        //next_comp_pass += pass_step;
    
        while (!get_event(_plist_info, phist_data)) {
          /* Check for "moving on" */
          if (_cur_pass > next_comp_pass) break;
          if (_hist_on) {
            skip_hist = DO_HIST;            /* Normally DO NOT skip histogramming */
            /* Get prompt or delay */
            prompt = _current_event;
        
            /* Get A detector from event */
            ax = _ax_crys;
            ay = _ay_crys;
        
            /* Get B detector from event */
            bx = _bx_crys;
            by = _by_crys;
            
            /* Do a "quick" check on the ring difference */
            itmp = ay - by;
            if ((itmp > _max_rd) || (-itmp > _max_rd)) skip_hist = SKIP_HIST;
        
            /* Skip histogramming if set */
            if (skip_hist != SKIP_HIST) {
              r_theta = -1L;
              /* Get offsets */
              Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                       &calc_proj, &calc_theta, &calc_ring_diff);
              /* Sinogram position */
              itmp = calc_proj + nprojs_d2;
              if ((itmp >= 0) && (itmp < nprojs)) {
                if ((calc_theta >= 0) && (calc_theta < nangs)) {
                  itmp += (calc_theta * nprojs);
                  r_theta = (int) itmp;
                }
              }
        
              if (r_theta >= sino_size) {
                sprintf(ErrBuf, "\nExceeded sino_size: %d.", r_theta);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              } else if (r_theta != -1) {
                /* Get axial offset */
                Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                /* Get offset into axial plane histogram */
                if ((ay - by) == calc_ring_diff) {
                  itmp = (ay << axial_shft) + by;
                  axial_offset = (ay * _axial_crys) + by;
                } else {
                  itmp = (by << axial_shft) + ay;
                  axial_offset = (by * _axial_crys) + ay;
                }
                sino_ptr = sino_offset[itmp];         /* Get axial offset */
                //sino_ptr = 0;                           /* ONLY a single sinogram plane */
                if (sino_ptr == -1) {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                } else if (sino_ptr >= _tot_Z) {
                  sprintf(ErrBuf, "\nExceeded _tot_Z: %d.", _tot_Z);
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                  skip_hist = SKIP_HIST;
                } else if (sino_ptr != -1) {
                  //sino_ptr *= sino_size;
                  if ((sino_ptr < 0) || (sino_ptr >= _tot_Z)) {
                    if (_log_ptr != NULL) {
                      fprintf(_log_ptr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                      (sino_ptr + r_theta), _tot_coins);
                      fprintf(_log_ptr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    }
                    fprintf(stderr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                    (sino_ptr + r_theta), _tot_coins);
                    fprintf(stderr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    skip_hist = SKIP_HIST;
                  }
        
                  itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                  itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                  /* Check for "true" or "scatter" */
                  if (skip_hist == DO_HIST) {
                    /* Get correction factor */
                    itmp = calc_proj + nprojs_d2;
                    /* Get current "crystal" position in array */
                    cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                    rtmp = (pl_src[itmp] * 
                            axial_delay_prompt[axial_offset] * crys_inter_delay_prompt[cur_view + itmp]);
                    //rtmp = pl_src[itmp] / (crys_avg[itmp] * crys_inter[cur_view + itmp]);
                    /* Check for prompt or delay */
                    if (prompt) {
                      /* Increment axial ring histogram */
                      //axial_avg[axial_offset] += 1;
                      //faxial_avg[axial_offset] += rtmp;
                      axial_avg[sino_ptr] += 1;
                      faxial_avg[sino_ptr] += rtmp;
                      _prompt_counter++;    /* Increment prompts or singles */
                      _true_counter++;      /* Increment trues count */
                    } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                      /* Decrement axial ring histogram */
                      //axial_avg[axial_offset] -= 1;
                      //faxial_avg[axial_offset] -= rtmp;
                      axial_avg[sino_ptr] -= 1;
                      faxial_avg[sino_ptr] -= rtmp;
                      _delay_counter++;     /* Increment delays count */
                      _true_counter--;      /* Decrement trues count */
                    } else {
                      _unhist_delay_counter++;     /* Increment delays count */
                    }
                  }
                  /* Get total coincidences... */
                  _tot_coins++;
                  local_coins++;
                  if (next_coins <= local_coins) {
                    /* Get time for histogramming */
                    time(&t2);
                    del_t = difftime(t2, t1);
                    rtmp = (float) local_coins / (float) del_t;
                    fprintf(stdout, "Total events: %10I64d  at time %8.1f secs (processing %7d/sec).\r", 
                                     _tot_coins, 
                                     ((float) _elapsed_time / _time_ticks), (int) rtmp);
                    next_coins += 1000000L;
                  }
                } else {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  } else {
                    _unhist_delay_counter++;     /* Increment delays count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                }
              } else {
                /* Check for prompt or delay */
                if (prompt) {
                  _unhist_prompt_counter++;    /* Increment prompts or singles */
                  _unhist_true_counter++;      /* Increment trues count */
                } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                  _unhist_delay_counter++;     /* Increment delays count */
                  _unhist_true_counter--;      /* Decrement trues count */
                } else {
                  _unhist_delay_counter++;     /* Increment delays count */
                }
                _skip_counter++;                  /* Increment skip counter */
              }
            } else {
              /* Check for prompt or delay */
              if (prompt) {
                _unhist_prompt_counter++;    /* Increment prompts or singles */
                _unhist_true_counter++;      /* Increment trues count */
              } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                _unhist_delay_counter++;     /* Increment delays count */
                _unhist_true_counter--;      /* Decrement trues count */
              } else {
                _unhist_delay_counter++;     /* Increment delays count */
              }
              _skip_counter++;                    /* Increment skip counter */
            }
          } else {
            /* Check for prompt or delay */
            if (prompt) {
              _unhist_prompt_counter++;    /* Increment prompts or singles */
              _unhist_true_counter++;      /* Increment trues count */
            } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
              _unhist_delay_counter++;     /* Increment delays count */
              _unhist_true_counter--;      /* Decrement trues count */
            } else {
              _unhist_delay_counter++;     /* Increment delays count */
            }
            _skip_counter++;                    /* Increment skip counter */
          }
          if (_debug_ptr && (_debug & DEBUG_TIME) && (_tot_coins > 2048000L)) break;
        }

        /* Get time for histogramming */
        time(&t2);
        del_t = difftime(t2, t1);
        sprintf(ErrBuf, " Axial crystal component histogramming time: %f secs.", del_t);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "\n%s\n", ErrBuf);
    
        sprintf(ErrBuf, " Calculating axial crystal components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Get average axial plane efficiency */
        /*
        rtmp = 0.0F;
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            rtmp += faxial_avg[itmp];
          }
        }
        rtmp = (rtmp / (float) (_axial_crys * _axial_crys));
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            faxial_avg[itmp] = (faxial_avg[itmp] / rtmp);
            if (faxial_avg[itmp] <= MIN_NORM) faxial_avg[itmp] = 1.0F;
          }
        }
        */
        /* Get average axial plane efficiency PER axis */
        savg = 0.0F;
        for (i = 0; i < _nAxes; i++) {
          rtmp = 0.0F;
          ftmp_ptr = &faxial_avg[del_z[i]];
          for (j = 0; j < z_elems[i]; j++) {
            rtmp += ftmp_ptr[j];
          }
          if (rtmp != 0.0F) rtmp = ((float) z_elems[i] / rtmp);
          else rtmp = 1.0F;
          scnts = 0.0F;
          for (j = 0; j < z_elems[i]; j++) {
            ftmp_ptr[j] *= rtmp;
            if (ftmp_ptr[j] <= MIN_NORM) ftmp_ptr[j] = 1.0F;
            scnts += ftmp_ptr[j];
          }
          savg += (scnts / (float) z_elems[i]);
          if (i != 0) {
            rtmp = 0.0F;
            ftmp_ptr = &faxial_avg[del_z[i] + z_elems[i]];
            for (j = 0; j < z_elems[i]; j++) {
              rtmp += ftmp_ptr[j];
            }
            if (rtmp != 0.0F) rtmp = ((float) z_elems[i] / rtmp);
            else rtmp = 1.0F;
            scnts = 0.0F;
            for (j = 0; j < z_elems[i]; j++) {
              ftmp_ptr[j] *= rtmp;
              if (ftmp_ptr[j] <= MIN_NORM) ftmp_ptr[j] = 1.0F;
              scnts += ftmp_ptr[j];
            }
            savg += (scnts / (float) z_elems[i]);
          }
        }
        itmp = (2 * (_nAxes - 1)) + 1;
        if (savg != 0.0F) savg = ((float) itmp / savg);
        else savg = 1.0F;
        ftmp_ptr = faxial_avg;
        for (i = 0; i < _tot_Z; i++) {
          *ftmp_ptr *= savg;
          if (*ftmp_ptr <= MIN_NORM) *ftmp_ptr = 1.0F;
          ftmp_ptr++;
        }
        }
    
        /* Get time for "next" histogramming */
        time(&t1);
        local_coins = 0L;
        next_coins = 1000000L;
        /* Continue through the listmode data and get the "corrected" crystal interference & geometrics */
        /* Clear "average" float sinogram */
        for (i = 0; i < sino_size; i++) {
          fsino[i] = 0.0F;
        }
        /* Clear axial ring histogram */
        for (i = 0; i < axial_pwr2_sq; i++) {
          axial_avg[i] = 0L;
          faxial_avg[i] = 0.0F;
        }
    
        sprintf(ErrBuf, "Continue processing listmode data file for crystal interference and geometric components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        /* Set next component scan point - i.e. in "passes" */
        //next_comp_pass += pass_step;
    
        //while ((!get_event(_plist_info, phist_data)) && (_tevent_counter < 10000000L)) {
        while (!get_event(_plist_info, phist_data)) {
          /* Check for "moving on" */
          if (_cur_pass > next_comp_pass) break;
          if (_hist_on) {
            skip_hist = DO_HIST;            /* Normally DO NOT skip histogramming */
            /* Get prompt or delay */
            prompt = _current_event;
        
            /* Get A detector from event */
            ax = _ax_crys;
            ay = _ay_crys;
        
            /* Get B detector from event */
            bx = _bx_crys;
            by = _by_crys;
            
            /* Do a "quick" check on the ring difference */
            itmp = ay - by;
            if ((itmp > _max_rd) || (-itmp > _max_rd)) skip_hist = SKIP_HIST;
        
            /* Skip histogramming if set */
            if (skip_hist != SKIP_HIST) {
              r_theta = -1L;
              /* Get offsets */
              Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                       &calc_proj, &calc_theta, &calc_ring_diff);
              /* Sinogram position */
              itmp = calc_proj + nprojs_d2;
              if ((itmp >= 0) && (itmp < nprojs)) {
                if ((calc_theta >= 0) && (calc_theta < nangs)) {
                  itmp += (calc_theta * nprojs);
                  r_theta = (int) itmp;
                }
              }
        
              if (r_theta >= sino_size) {
                sprintf(ErrBuf, "\nExceeded sino_size: %d.", r_theta);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              } else if (r_theta != -1) {
                /* Get axial offset */
                Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                /* Get offset into axial plane histogram */
                if ((ay - by) == calc_ring_diff) {
                  itmp = (ay << axial_shft) + by;
                  axial_offset = (ay * _axial_crys) + by;
                } else {
                  itmp = (by << axial_shft) + ay;
                  axial_offset = (by * _axial_crys) + ay;
                }
                sino_ptr = sino_offset[itmp];         /* Get axial offset */
                //sino_ptr = 0;                           /* ONLY a single sinogram plane */
                if (sino_ptr == -1) {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                } else if (sino_ptr >= _tot_Z) {
                  sprintf(ErrBuf, "\nExceeded _tot_Z: %d.", _tot_Z);
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                  skip_hist = SKIP_HIST;
                } else if (sino_ptr != -1) {
                  //sino_ptr *= sino_size;
                  if ((sino_ptr < 0) || (sino_ptr >= _tot_Z)) {
                    if (_log_ptr != NULL) {
                      fprintf(_log_ptr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                      (sino_ptr + r_theta), _tot_coins);
                      fprintf(_log_ptr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    }
                    fprintf(stderr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                    (sino_ptr + r_theta), _tot_coins);
                    fprintf(stderr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    skip_hist = SKIP_HIST;
                  }
        
                  itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                  itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                  /* Check for "true" or "scatter" */
                  if (skip_hist == DO_HIST) {
                    /* Get correction factor */
                    itmp = calc_proj + nprojs_d2;
                    /* Get current "crystal" position in array */
                    cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                    /* Get axial crystal component correction */
                    scnts = axial_delay_prompt[sino_ptr];
                    rtmp =  crys_inter_delay_prompt[cur_view + itmp];
                    //rtmp = 1.0F;
                    //rtmp = (axial_delay_prompt[axial_offset] * crys_inter_delay_prompt[cur_view + itmp]);
                    //rtmp = (axial_delay_prompt[sino_ptr] * crys_inter_delay_prompt[cur_view + itmp]);
                    /* Check for prompt or delay */
                    if (prompt) {
                      /* Increment average sinogram LOR */
                      fsino[r_theta] += rtmp;
                      //axial_avg[sino_ptr] += 1;
                      //faxial_avg[sino_ptr] += scnts;
                
                      _prompt_counter++;    /* Increment prompts or singles */
                      _true_counter++;      /* Increment trues count */
                    } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                      /* Delays are ALWAYS subtracted for component norm */
                      fsino[r_theta] -= rtmp;
                      //axial_avg[sino_ptr] -= 1;
                      //faxial_avg[sino_ptr] -= scnts;
                
                      _delay_counter++;     /* Increment delays count */
                      _true_counter--;      /* Decrement trues count */
                    } else {
                      _unhist_delay_counter++;     /* Increment delays count */
                    }
                  }
                  /* Get total coincidences... */
                  _tot_coins++;
                  local_coins++;
                  if (next_coins <= local_coins) {
                    /* Get time for histogramming */
                    time(&t2);
                    del_t = difftime(t2, t1);
                    rtmp = (float) local_coins / (float) del_t;
                    fprintf(stdout, "Total events: %10I64d  at time %8.1f secs (processing %7d/sec).\r", 
                                     _tot_coins, 
                                     ((float) _elapsed_time / _time_ticks), (int) rtmp);
                    next_coins += 1000000L;
                  }
                } else {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  } else {
                    _unhist_delay_counter++;     /* Increment delays count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                }
              } else {
                /* Check for prompt or delay */
                if (prompt) {
                  _unhist_prompt_counter++;    /* Increment prompts or singles */
                  _unhist_true_counter++;      /* Increment trues count */
                } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                  _unhist_delay_counter++;     /* Increment delays count */
                  _unhist_true_counter--;      /* Decrement trues count */
                } else {
                  _unhist_delay_counter++;     /* Increment delays count */
                }
                _skip_counter++;                  /* Increment skip counter */
              }
            } else {
              /* Check for prompt or delay */
              if (prompt) {
                _unhist_prompt_counter++;    /* Increment prompts or singles */
                _unhist_true_counter++;      /* Increment trues count */
              } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                _unhist_delay_counter++;     /* Increment delays count */
                _unhist_true_counter--;      /* Decrement trues count */
              } else {
                _unhist_delay_counter++;     /* Increment delays count */
              }
              _skip_counter++;                    /* Increment skip counter */
            }
          } else {
            /* Check for prompt or delay */
            if (prompt) {
              _unhist_prompt_counter++;    /* Increment prompts or singles */
              _unhist_true_counter++;      /* Increment trues count */
            } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
              _unhist_delay_counter++;     /* Increment delays count */
              _unhist_true_counter--;      /* Decrement trues count */
            } else {
              _unhist_delay_counter++;     /* Increment delays count */
            }
            _skip_counter++;                    /* Increment skip counter */
          }
          if (_debug_ptr && (_debug & DEBUG_TIME) && (_tot_coins > 2048000L)) break;
        }
        
        //} /* End of "norm_sino_in" */

        /* Get time for histogramming */
        time(&t2);
        del_t = difftime(t2, t1);
        sprintf(ErrBuf, " Average sinogram histogramming time: %f secs.", del_t);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "\n%s\n", ErrBuf);
    
        /* Norm as "component"-based */
        sprintf(ErrBuf, "Calculating crystal interference and geometric components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        /* "Correct" sinogram with rotating source to "plane" source correction */
        sprintf(ErrBuf, " Correct sinogram for rotating source and compute average.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Clear "average" profile */
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = 0.0F;
        }
        /* Find average profile */
        for (i = 0; i < nangs; i++) {
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            fsino[itmp + j] *= pl_src[j];
            crys_avg[j] += fsino[itmp + j];
          }
        }
        rtmp = (float) nangs;
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = (crys_avg[i] / rtmp);
        }
        /* Find "average" sinogram */
        ftmp_ptr = &fsino[sino_size];
        for (i = 0; i < nangs; i++) {
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            if (crys_avg[j] != 0.0F) {
              ftmp_ptr[itmp + j] = (fsino[itmp + j] / crys_avg[j]);
            } else {
              ftmp_ptr[itmp + j] = 1.0F;
            }
          }
        }
    
        /* Clear crystal interference array */
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter[i] = 0.0F;
        }
        /* Calculate the crystal interference pattern and average */
        for (i = 0; i < nangs; i++) {
          /* Get current "crystal" position in array */
          cur_view = (i % _trans_crys_per_blk) * nprojs;
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            crys_inter[cur_view + j] += ftmp_ptr[itmp + j];
          }
        }
        /* Make it the "average" */
        rtmp = (float) nangs / (float) _trans_crys_per_blk;
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter[i] = (crys_inter[i] / rtmp);
        }
        /* Output crystal interference pattern, if needed */
        if (_crys_ptr != NULL) {
          sprintf(ErrBuf, "Writing crystal interference data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                           study_inter_cnt, _crys_ptr);
          if (rtn_cnt != study_inter_cnt) {
            sprintf(ErrBuf, "Error writing crystal interference file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
        }
    
    
        /* Correct "average" sinogram for crystal interference pattern and 
             calculate correction for geometry */
        sprintf(ErrBuf, "Calculating geometric correction.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Clear geometric profile */
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = 0.0F;
        }
        for (i = 0; i < nangs; i++) {
          itmp = i * nprojs;
          /* Get current "crystal" position in array */
          cur_view = (i % _trans_crys_per_blk) * nprojs;
          for (j = 0; j < nprojs; j++) {
            if (crys_inter[cur_view + j] != 0.0F) {
              crys_avg[j] += (fsino[itmp + j] / crys_inter[cur_view + j]);
            } else {
              crys_avg[j] += 1.0F;
            }
          }
        }
        savg = 0.0;
        rtmp = (float) nangs;
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = (crys_avg[i] / rtmp);
          savg += crys_avg[i];
        }
        /* Find the average */
        savg = (savg / (float) nprojs);
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = (crys_avg[i] / savg);
        }
        /* Check for output of geometric profile */
        if (_geom_ptr != NULL) {
          if (_log_ptr != NULL) {
            fprintf(_log_ptr, "Writing geometric profile data.\n");
          }
          fprintf(stdout, "Writing geometric profile data.\n");
          rtn_cnt = fwrite((char *) crys_avg, sizeof(float), 
                           nprojs, _geom_ptr);
          if (rtn_cnt != nprojs) {
            sprintf(ErrBuf, "Error writing geometric profile file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
        }
    
       /* Skip remaining processing */
       if (!(_debug & DEBUG_COMP_NORM)) {
    
        //if (FALSE) {
        /* Continue to process listmode data and get the "corrected" axial crystal components */
        
        /* Get time for "next" histogramming */
        time(&t1);
        local_coins = 0L;
        next_coins = 1000000L;
        /* Clear axial ring histogram */
        for (i = 0; i < axial_pwr2_sq; i++) {
          axial_avg[i] = 0L;
          faxial_avg[i] = 0.0F;
        }
    
        sprintf(ErrBuf, "Continue processing listmode data file for axial crystal components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        /* Set next component scan point - i.e. in "passes" */
        next_comp_pass += pass_step;
    
        while (!get_event(_plist_info, phist_data)) {
          /* Check for "moving on" */
          if (_cur_pass > next_comp_pass) break;
          if (_hist_on) {
            skip_hist = DO_HIST;            /* Normally DO NOT skip histogramming */
            /* Get prompt or delay */
            prompt = _current_event;
        
            /* Get A detector from event */
            ax = _ax_crys;
            ay = _ay_crys;
        
            /* Get B detector from event */
            bx = _bx_crys;
            by = _by_crys;
            
            /* Do a "quick" check on the ring difference */
            itmp = ay - by;
            if ((itmp > _max_rd) || (-itmp > _max_rd)) skip_hist = SKIP_HIST;
        
            /* Skip histogramming if set */
            if (skip_hist != SKIP_HIST) {
              r_theta = -1L;
              /* Get offsets */
              Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                       &calc_proj, &calc_theta, &calc_ring_diff);
              /* Sinogram position */
              itmp = calc_proj + nprojs_d2;
              if ((itmp >= 0) && (itmp < nprojs)) {
                if ((calc_theta >= 0) && (calc_theta < nangs)) {
                  itmp += (calc_theta * nprojs);
                  r_theta = (int) itmp;
                }
              }
        
              if (r_theta >= sino_size) {
                sprintf(ErrBuf, "\nExceeded sino_size: %d.", r_theta);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              } else if (r_theta != -1) {
                /* Get axial offset */
                Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                /* Get offset into axial plane histogram */
                if ((ay - by) == calc_ring_diff) {
                  itmp = (ay << axial_shft) + by;
                  axial_offset = (ay * _axial_crys) + by;
                } else {
                  itmp = (by << axial_shft) + ay;
                  axial_offset = (by * _axial_crys) + ay;
                }
                sino_ptr = sino_offset[itmp];         /* Get axial offset */
                //sino_ptr = 0;                           /* ONLY a single sinogram plane */
                if (sino_ptr == -1) {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                } else if (sino_ptr >= _tot_Z) {
                  sprintf(ErrBuf, "\nExceeded _tot_Z: %d.", _tot_Z);
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                  skip_hist = SKIP_HIST;
                } else if (sino_ptr != -1) {
                  //sino_ptr *= sino_size;
                  if ((sino_ptr < 0) || (sino_ptr >= _tot_Z)) {
                    if (_log_ptr != NULL) {
                      fprintf(_log_ptr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                      (sino_ptr + r_theta), _tot_coins);
                      fprintf(_log_ptr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    }
                    fprintf(stderr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                    (sino_ptr + r_theta), _tot_coins);
                    fprintf(stderr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    skip_hist = SKIP_HIST;
                  }
        
                  itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                  itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                  /* Check for "true" or "scatter" */
                  if (skip_hist == DO_HIST) {
                    /* Get correction factor */
                    itmp = calc_proj + nprojs_d2;
                    /* Get current "crystal" position in array */
                    cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                    /* Get axial crystal component correction */
                    rtmp = (pl_src[itmp] * 
                            axial_delay_prompt[sino_ptr] * crys_inter_delay_prompt[cur_view + itmp]) / 
                           (crys_avg[itmp] * crys_inter[cur_view + itmp]);
                    /* Check for  or delay */
                
                    if (prompt) {
                      /* Increment axial ring histogram */
                      //axial_avg[axial_offset] += 1;
                      //faxial_avg[axial_offset] += rtmp;
                      axial_avg[sino_ptr] += 1;
                      faxial_avg[sino_ptr] += rtmp;
                      _prompt_counter++;    /* Increment prompts or singles */
                      _true_counter++;      /* Increment trues count */
                    } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                      /* Decrement axial ring histogram */
                      //axial_avg[axial_offset] -= 1;
                      //faxial_avg[axial_offset] -= rtmp;
                      axial_avg[sino_ptr] -= 1;
                      faxial_avg[sino_ptr] -= rtmp;
                      _delay_counter++;     /* Increment delays count */
                      _true_counter--;      /* Decrement trues count */
                    }
                  }
                  /* Get total coincidences... */
                  _tot_coins++;
                  local_coins++;
                  if (next_coins <= local_coins) {
                    /* Get time for histogramming */
                    time(&t2);
                    del_t = difftime(t2, t1);
                    rtmp = (float) local_coins / (float) del_t;
                    fprintf(stdout, "Total events: %10I64d  at time %8.1f secs (processing %7d/sec).\r", 
                                     _tot_coins, 
                                     ((float) _elapsed_time / _time_ticks), (int) rtmp);
                    next_coins += 1000000L;
                  }
                } else {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  } else {
                    _unhist_delay_counter++;     /* Increment delays count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                }
              } else {
                /* Check for prompt or delay */
                if (prompt) {
                  _unhist_prompt_counter++;    /* Increment prompts or singles */
                  _unhist_true_counter++;      /* Increment trues count */
                } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                  _unhist_delay_counter++;     /* Increment delays count */
                  _unhist_true_counter--;      /* Decrement trues count */
                } else {
                  _unhist_delay_counter++;     /* Increment delays count */
                }
                _skip_counter++;                  /* Increment skip counter */
              }
            } else {
              /* Check for prompt or delay */
              if (prompt) {
                _unhist_prompt_counter++;    /* Increment prompts or singles */
                _unhist_true_counter++;      /* Increment trues count */
              } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                _unhist_delay_counter++;     /* Increment delays count */
                _unhist_true_counter--;      /* Decrement trues count */
              } else {
                _unhist_delay_counter++;     /* Increment delays count */
              }
              _skip_counter++;                    /* Increment skip counter */
            }
          } else {
            /* Check for prompt or delay */
            if (prompt) {
              _unhist_prompt_counter++;    /* Increment prompts or singles */
              _unhist_true_counter++;      /* Increment trues count */
            } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
              _unhist_delay_counter++;     /* Increment delays count */
              _unhist_true_counter--;      /* Decrement trues count */
            } else {
              _unhist_delay_counter++;     /* Increment delays count */
            }
            _skip_counter++;                    /* Increment skip counter */
          }
          if (_debug_ptr && (_debug & DEBUG_TIME) && (_tot_coins > 2048000L)) break;
        }

        /* Get time for histogramming */
        time(&t2);
        del_t = difftime(t2, t1);
        sprintf(ErrBuf, " Axial crystal component histogramming time: %f secs.", del_t);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "\n%s\n", ErrBuf);
        
        //}   /* End of "FALSE" */
    
        sprintf(ErrBuf, " Calculating axial crystal components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Get average axial plane efficiency */
        /*
        rtmp = 0.0F;
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            rtmp += faxial_avg[itmp];
          }
        }
        rtmp = (rtmp / (float) (_axial_crys * _axial_crys));
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            faxial_avg[itmp] = (faxial_avg[itmp] / rtmp);
            if (faxial_avg[itmp] <= MIN_NORM) faxial_avg[itmp] = 1.0F;
          }
        }
        */
        /* Get average axial plane efficiency PER axis */
        /*
        savg = 0.0F;
        for (i = 0; i < _nAxes; i++) {
          rtmp = 0.0F;
          ftmp_ptr = &faxial_avg[del_z[i]];
          for (j = 0; j < z_elems[i]; j++) {
            rtmp += ftmp_ptr[j];
          }
          if (rtmp != 0.0F) rtmp = ((float) z_elems[i] / rtmp);
          else rtmp = 1.0F;
          scnts = 0.0F;
          for (j = 0; j < z_elems[i]; j++) {
            ftmp_ptr[j] *= rtmp;
            if (ftmp_ptr[j] <= MIN_NORM) ftmp_ptr[j] = 1.0F;
            scnts += ftmp_ptr[j];
          }
          savg += (scnts / (float) z_elems[i]);
          if (i != 0) {
            rtmp = 0.0F;
            ftmp_ptr = &faxial_avg[del_z[i] + z_elems[i]];
            for (j = 0; j < z_elems[i]; j++) {
              rtmp += ftmp_ptr[j];
            }
            if (rtmp != 0.0F) rtmp = ((float) z_elems[i] / rtmp);
            else rtmp = 1.0F;
            scnts = 0.0F;
            for (j = 0; j < z_elems[i]; j++) {
              ftmp_ptr[j] *= rtmp;
              if (ftmp_ptr[j] <= MIN_NORM) ftmp_ptr[j] = 1.0F;
              scnts += ftmp_ptr[j];
            }
            savg += (scnts / (float) z_elems[i]);
          }
        }
        itmp = (2 * (_nAxes - 1)) + 1;
        if (savg != 0.0F) savg = ((float) itmp / savg);
        else savg = 1.0F;
        ftmp_ptr = faxial_avg;
        for (i = 0; i < _tot_Z; i++) {
          *ftmp_ptr *= savg;
          if (*ftmp_ptr <= MIN_NORM) *ftmp_ptr = 1.0F;
          ftmp_ptr++;
        }
        */
    
        /* End of "iterative" loop */
    
        //if (_debug & DEBUG_ROTATING_CORR) {
        /* Continue through the listmode data and get the "corrected" crystal efficiencies */
    
        /* Get time for "next" histogramming */
        time(&t1);
        local_coins = 0L;
        next_coins = 1000000L;
        /* Clear crystal efficiencies */
        for (i = 0; i < tot_crys; i++) {
          crys_hist[i] = 0L;
          fcrys_hist[i] = 0.0F;
        }
    
        /* Set next component scan point - i.e. in "passes" */
        next_comp_pass += pass_step;
    
        sprintf(ErrBuf, "Continue processing listmode data file for crystal efficiencies.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        //while ((!get_event(_plist_info, phist_data)) && (_tevent_counter < 10000000L)) {
        while (!get_event(_plist_info, phist_data)) {
          /* Check for debug and "moving on: */
          if ((_debug & DEBUG_COMP_NORM) && (_cur_pass > next_comp_pass)) break;
          if (_hist_on) {
            skip_hist = DO_HIST;            /* Normally DO NOT skip histogramming */
            /* Get prompt or delay */
            prompt = _current_event;
        
            /* Get A detector from event */
            ax = _ax_crys;
            ay = _ay_crys;
        
            /* Get B detector from event */
            bx = _bx_crys;
            by = _by_crys;
        
            /* Do a "quick" check on the ring difference */
            itmp = ay - by;
            if ((itmp > _max_rd) || (-itmp > _max_rd)) skip_hist = SKIP_HIST;
            /* ONLY do the "DIRECTS" */
            if (itmp != 0) skip_hist = SKIP_HIST;
        
            /* Skip histogramming if set */
            if (skip_hist != SKIP_HIST) {
              r_theta = -1L;
              /* Get offsets */
              Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                       &calc_proj, &calc_theta, &calc_ring_diff);
              /* Sinogram position */
              itmp = calc_proj + nprojs_d2;
              if ((itmp >= 0) && (itmp < nprojs)) {
                if ((calc_theta >= 0) && (calc_theta < nangs)) {
                  itmp += (calc_theta * nprojs);
                  r_theta = (int) itmp;
                }
              }
        
              if (r_theta >= sino_size) {
                sprintf(ErrBuf, "\nExceeded sino_size: %d.", r_theta);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              } else if (r_theta != -1) {
                /* Get axial offset */
                Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                /* Get offset into axial plane histogram */
                if ((ay - by) == calc_ring_diff) {
                  itmp = (ay << axial_shft) + by;
                  axial_offset = (ay * _axial_crys) + by;
                } else {
                  itmp = (by << axial_shft) + ay;
                  axial_offset = (by * _axial_crys) + ay;
                }
                sino_ptr = sino_offset[itmp];         /* Get axial offset */
                //sino_ptr = 0;                           /* ONLY a single sinogram plane */
                if (sino_ptr == -1) {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                } else if (sino_ptr >= _tot_Z) {
                  sprintf(ErrBuf, "\nExceeded _tot_Z: %d.", _tot_Z);
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                  skip_hist = SKIP_HIST;
                } else if (sino_ptr != -1) {
                  //sino_ptr *= sino_size;
                  if ((sino_ptr < 0) || (sino_ptr >= _tot_Z)) {
                    if (_log_ptr != NULL) {
                      fprintf(_log_ptr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                      (sino_ptr + r_theta), _tot_coins);
                      fprintf(_log_ptr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    }
                    fprintf(stderr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                    (sino_ptr + r_theta), _tot_coins);
                    fprintf(stderr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    skip_hist = SKIP_HIST;
                  }
                  
                  itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                  itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                
                  /* Use only if "direct" */
                  //if (ay != by) skip_hist = SKIP_HIST;
                  /* Check for "true" or "scatter" */
                  if (skip_hist == DO_HIST) {
                    /* Get correction factor */
                    itmp = calc_proj + nprojs_d2;
                    /* Get current "crystal" position in array */
                    cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                    /* Get components correction */
                    //rtmp = (axial_delay_prompt[axial_offset] * crys_inter_delay_prompt[cur_view + itmp]) / 
                    //       (crys_avg[itmp] * crys_inter[cur_view + itmp] * 
                    //        faxial_avg[sino_ptr]);
                    rtmp = (axial_delay_prompt[sino_ptr] * crys_inter_delay_prompt[cur_view + itmp]) / 
                           (crys_avg[itmp] * crys_inter[cur_view + itmp] * 
                            faxial_avg[sino_ptr]);
                    //rtmp = 1.0F / (crys_avg[itmp] * crys_inter[cur_view + itmp] * faxial_avg[sino_ptr]);
                    /* Check for prompt or delay */
                    if (prompt) {
                      /* Increment crystal efficiency histogram */
                      crys_hist[itmpA] += 1;
                      fcrys_hist[itmpA] += rtmp;
                      crys_hist[itmpB] += 1;
                      fcrys_hist[itmpB] += rtmp;
                      _prompt_counter++;    /* Increment prompts or singles */
                      _true_counter++;      /* Increment trues count */
                    } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                      /* Decrement crystal efficiency histogram */
                      crys_hist[itmpA] -= 1;
                      fcrys_hist[itmpA] -= rtmp;
                      crys_hist[itmpB] -= 1;
                      fcrys_hist[itmpB] -= rtmp;
                      _delay_counter++;     /* Increment delays count */
                      _true_counter--;      /* Decrement trues count */
                    }
                  }
                  /* Get total coincidences... */
                  _tot_coins++;
                  local_coins++;
                  if (next_coins <= local_coins) {
                    /* Get time for histogramming */
                    time(&t2);
                    del_t = difftime(t2, t1);
                    rtmp = (float) local_coins / (float) del_t;
                    fprintf(stdout, "Total events: %10I64d  at time %8.1f secs (processing %7d/sec).\r", 
                                     _tot_coins, 
                                     ((float) _elapsed_time / _time_ticks), (int) rtmp);
                    next_coins += 1000000L;
                  }
                } else {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  } else {
                    _unhist_delay_counter++;     /* Increment delays count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                }
              } else {
                /* Check for prompt or delay */
                if (prompt) {
                  _unhist_prompt_counter++;    /* Increment prompts or singles */
                  _unhist_true_counter++;      /* Increment trues count */
                } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                  _unhist_delay_counter++;     /* Increment delays count */
                  _unhist_true_counter--;      /* Decrement trues count */
                } else {
                  _unhist_delay_counter++;     /* Increment delays count */
                }
                _skip_counter++;                  /* Increment skip counter */
              }
            } else {
              /* Check for prompt or delay */
              if (prompt) {
                _unhist_prompt_counter++;    /* Increment prompts or singles */
                _unhist_true_counter++;      /* Increment trues count */
              } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                _unhist_delay_counter++;     /* Increment delays count */
                _unhist_true_counter--;      /* Decrement trues count */
              } else {
                _unhist_delay_counter++;     /* Increment delays count */
              }
              _skip_counter++;                    /* Increment skip counter */
            }
          } else {
            /* Check for prompt or delay */
            if (prompt) {
              _unhist_prompt_counter++;    /* Increment prompts or singles */
              _unhist_true_counter++;      /* Increment trues count */
            } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
              _unhist_delay_counter++;     /* Increment delays count */
              _unhist_true_counter--;      /* Decrement trues count */
            } else {
              _unhist_delay_counter++;     /* Increment delays count */
            }
            _skip_counter++;                    /* Increment skip counter */
          }
          if (_debug_ptr && (_debug & DEBUG_TIME) && (_tot_coins > 2048000L)) break;
        }
    
        /* Get time for histogramming */
        time(&t2);
        del_t = difftime(t2, t1);
        sprintf(ErrBuf, " Crystal efficiency histogramming time: %f secs.", del_t);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "\n%s\n", ErrBuf);
    
        /* Get average crystal efficiency */
        savg = 0.0F;
        for (i = 0; i < tot_crys; i++) {
          savg += fcrys_hist[i];
        }
        rtmp = savg / (float) tot_crys;
        for (i = 0; i < tot_crys; i++) {
          fcrys_hist[i] = fcrys_hist[i] / rtmp;
        }
        /* Store an "integer" version of the efficiency */
        for (i = 0; i < tot_crys; i++) {
          rtmp = EFF_OUTPUT_FACTOR * fcrys_hist[i];
          crys_hist[i] = (int) rtmp;
        }
        
        if (_eff_ptr != NULL) {
          sprintf(ErrBuf, "Writing crystal efficiency histogram.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);   
          for (i = 0; i < _axial_crys; i++) {
            /* Output each ring */
            rtn_cnt = fwrite(&crys_hist[i * _crys_per_ring], sizeof(int), 
                             _crys_per_ring, _eff_ptr);
            if (rtn_cnt != _crys_per_ring) {
              sprintf(ErrBuf, "Error writing crystal efficiency histogram.");
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              /* Free any arrays that have been created */
              free_comp_norm_data(&comp_norm_data);
              return(FAILURE);
            }
          }
        }
       }    /* End of "DEBUG_COMP_NORM" if */
           /* Listmode data */
      }   /* End of "sino_in" if-then-else */
    
    } /* End of DEBUG_INPUT_COMP_NORM */
    
    
    /* Get the axial, transaxial, and block crystal efficiencies */
    for (i = 0; i < tot_crys; i++) {
      /* Get transaxial block */
      ax = (i % _crys_per_ring) / _trans_crys_per_blk;
      /* Get axial block */
      ay = (i / _crys_per_ring) / _axial_crys_per_blk;
      /* Add counts */
      axial_crys_hist[ay] += (fcrys_hist[i] / (float) crys_hist[i]);
      transaxial_crys_hist[ax] += (fcrys_hist[i] / (float) crys_hist[i]);
      
      /* Get transaxial block crystal */
      ax = (i % _crys_per_ring) % _trans_crys_per_blk;
      /* Get axial block crystal */
      ay = (i / _crys_per_ring) % _axial_crys_per_blk;
      /* Add counts */
      blk_crys_hist[(ay * _trans_crys_per_blk) + ax] += fcrys_hist[i];
    }
    /* Get the axial crystal efficiency average and form "correction" */
    savg = 0.0F;
    for (i = 0; i < _num_axial_blks; i++) {
      savg += axial_crys_hist[i];
    }
    rtmp = savg / (float) _num_axial_blks;
    for (i = 0; i < _num_axial_blks; i++) {
      if (axial_crys_hist[i] > 0.0F) axial_crys_hist[i] = (rtmp / axial_crys_hist[i]);
      else axial_crys_hist[i] = 0.0F;
      /* Don't use correction, if not "3D" */
      //if (_span > 3) axial_crys_hist[i] = 1.0F;
    }
    /* Get the transaxial crystal efficiency average and form "correction" */
    savg = 0.0F;
    for (i = 0; i < _num_trans_blks; i++) {
      savg += transaxial_crys_hist[i];
    }
    rtmp = savg / (float) _num_trans_blks;
    for (i = 0; i < _num_trans_blks; i++) {
      if (transaxial_crys_hist[i] > 0.0F) transaxial_crys_hist[i] = (rtmp / transaxial_crys_hist[i]);
      else transaxial_crys_hist[i] = 0.0F;
      /* Don't use correction, if not "3D" */
      //if (_span > 3) transaxial_crys_hist[i] = 1.0F;
    }
    /* Get the axial/transaxial block crystal efficiency and block average */
    savg = 0.0F;
    itmp = _axial_crys_per_blk * _trans_crys_per_blk;
    for (i = 0; i < itmp; i++) {
      /* Get transaxial crystal */
      ax = i % _trans_crys_per_blk;
      /* Get axial crystal */
      ay = i / _trans_crys_per_blk;
      /* Add counts */
      axial_blk_crys_hist[ay] += blk_crys_hist[i];
      transaxial_blk_crys_hist[ax] += blk_crys_hist[i];
      savg += blk_crys_hist[i];
    }
    rtmp = savg / (float) itmp;
    if (rtmp <= 0.0F) rtmp = 1.0F;
    for (i = 0; i < itmp; i++) {
      blk_crys_hist[i] = (blk_crys_hist[i] / rtmp);
    }
    /* Get average axial/transaxial block crystal efficiency */
    savg = 0.0F;
    for (i = 0; i < _axial_crys_per_blk; i++) {
      savg += axial_blk_crys_hist[i];
    }
    rtmp = savg / (float) _axial_crys_per_blk;
    if (rtmp <= 0.0F) rtmp = 1.0F;
    for (i = 0; i < _axial_crys_per_blk; i++) {
      axial_blk_crys_hist[i] = (axial_blk_crys_hist[i] / rtmp);
    }
    savg = 0.0F;
    for (i = 0; i < _trans_crys_per_blk; i++) {
      savg += transaxial_blk_crys_hist[i];
    }
    rtmp = savg / (float) _trans_crys_per_blk;
    if (rtmp <= 0.0F) rtmp = 1.0F;
    for (i = 0; i < _trans_crys_per_blk; i++) {
      transaxial_blk_crys_hist[i] = (transaxial_blk_crys_hist[i] / rtmp);
    }
    
    /* Get average crystal efficiency and correct for axial and transaxial "errors" */
    savg = 0.0F;
    for (i = 0; i < tot_crys; i++) {
      /* Get transaxial block */
      ax = (i % _crys_per_ring) / _trans_crys_per_blk;
      /* Get axial block */
      ay = (i / _crys_per_ring) / _axial_crys_per_blk;
      fcrys_hist[i] = ((fcrys_hist[i] / (float) crys_hist[i]) * 
                       axial_crys_hist[ay] * transaxial_crys_hist[ax]);
      //fcrys_hist[i] = (fcrys_hist[i] / (float) crys_hist[i]);
      savg += fcrys_hist[i];
    }
    rtmp = savg / (float) tot_crys;
    if (rtmp <= 0.0F) rtmp = 1.0F;
    for (i = 0; i < tot_crys; i++) {
      fcrys_hist[i] = (fcrys_hist[i] / rtmp);
    }
    /* Store an "integer" version of the efficiency */
    for (i = 0; i < tot_crys; i++) {
      rtmp = EFF_OUTPUT_FACTOR * fcrys_hist[i];
      crys_hist[i] = (int) rtmp;
    }
    
    if (_eff_ptr != NULL) {
      sprintf(ErrBuf, "Writing crystal efficiency histogram.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _axial_crys; i++) {
        /* Output each ring */
        rtn_cnt = fwrite(&crys_hist[i * _crys_per_ring], sizeof(int), 
                         _crys_per_ring, _eff_ptr);
        if (rtn_cnt != _crys_per_ring) {
          sprintf(ErrBuf, "Error writing crystal efficiency histogram.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE);
        }
      }
    }
    
    /* Output the components into binary data files */
    /* Output the crystal interferences */
    strcpy(str0, _base_output_filename);
    strcat(str0, "_crystal_interference.dat");
    /* Open the file by just doing a write with "wb" */
    fptr = fopen(str0, "wb");     /* Open the file */
    if (fptr == NULL) {                   /* A "real" problem now */
      sprintf(ErrBuf, "Error opening crystal interference file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE); 
    }
    sprintf(ErrBuf, "Writing crystal interference data - %s.", str0);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                     study_inter_cnt, fptr);
    if (rtn_cnt != study_inter_cnt) {
      sprintf(ErrBuf, "Error writing crystal interference file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      fclose(fptr);
      return(FAILURE);
    }
    fclose(fptr);
    /* Output the geometric profile */
    strcpy(str0, _base_output_filename);
    strcat(str0, "_geometric.dat");
    /* Open the file by just doing a write with "wb" */
    fptr = fopen(str0, "wb");     /* Open the file */
    if (fptr == NULL) {                   /* A "real" problem now */
      sprintf(ErrBuf, "Error opening geometric profile file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE);
    }
    fprintf(stdout, "Writing geometric profile data - %s.\n", str0);
    rtn_cnt = fwrite((char *) crys_avg, sizeof(float), 
                     nprojs, fptr);
    if (rtn_cnt != nprojs) {
      sprintf(ErrBuf, "Error writing geometric profile file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      fclose(fptr);
      return(FAILURE);
    }
    fclose(fptr);
    
    /* Output the crystal interferences and geometric profile to the "default" normalization 
         directory as well, unless it's "local" only */
    if (!_local) {
      /* Output the crystal interferences */
      strcpy(str0, _base_norm_dir);
      strcat(str0, _pModel->model_name);
      strcat(str0, "_crystal_interference.dat");
      /* Open the file by just doing a write with "wb" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing crystal interference data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                       study_inter_cnt, fptr);
      if (rtn_cnt != study_inter_cnt) {
        sprintf(ErrBuf, "Error writing crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
      /* Output the geometric profile */
      strcpy(str0, _base_norm_dir);
      strcat(str0, _pModel->model_name);
      strcat(str0, "_geometric.dat");
      /* Open the file by just doing a write with "wb" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE);
      }
      fprintf(stdout, "Writing geometric profile data - %s.\n", str0);
      rtn_cnt = fwrite((char *) crys_avg, sizeof(float), 
                       nprojs, fptr);
      if (rtn_cnt != nprojs) {
        sprintf(ErrBuf, "Error writing geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
    }
    
    /* Output crystal axial geometric components */
    strcpy(str0, _base_output_filename);
    strcat(str0, "_crystal_axial_geometric.dat");
    /* Open the file by just doing a write with "wb" */
    fptr = fopen(str0, "wb");     /* Open the file */
    if (fptr == NULL) {                   /* A "real" problem now */
      sprintf(ErrBuf, "Error opening crystal axial geometric file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE); 
    }
    sprintf(ErrBuf, "Writing crystal axial geometric data - %s.", str0);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    //rtn_cnt = fwrite((char *) faxial_avg, sizeof(float), 
    //                 axial_crys_sq, fptr);
    rtn_cnt = fwrite((char *) faxial_avg, sizeof(float), 
                     _tot_Z, fptr);
    //if (rtn_cnt != axial_crys_sq) {
    if (rtn_cnt != _tot_Z) {
      sprintf(ErrBuf, "Error writing crystal axial geometric file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      fclose(fptr);
      return(FAILURE);
    }
    fclose(fptr);
    
    /* Output crystal efficiencies */
    strcpy(str0, _base_output_filename);
    strcat(str0, "_crystal_efficiencies.eff");
    /* Open the file by just doing a write with "wb" */
    fptr = fopen(str0, "wb");     /* Open the file */
    if (fptr == NULL) {                   /* A "real" problem now */
      sprintf(ErrBuf, "Error opening crystal efficiency file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE); 
    }
    sprintf(ErrBuf, "Writing crystal efficiency data - %s.", str0);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);   
    for (i = 0; i < _axial_crys; i++) {
      /* Output each ring */
      rtn_cnt = fwrite(&crys_hist[i * _crys_per_ring], sizeof(int), 
                       _crys_per_ring, fptr);
      if (rtn_cnt != _crys_per_ring) {
        sprintf(ErrBuf, "Error writing crystal efficiency file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
    }
    fclose(fptr);
    
    /* Check for output of component norm into text data file */
    if (_debug & DEBUG_COMP_NORM_TXT) {
      /* Setup drive and directory */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_crystal_interference.txt");
      /* Open the file by just doing a write with "wt" */
      fptr = fopen(str0, "wt");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening crystal interference text file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing crystal interference data as text - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      for (i = 0; i < _trans_crys_per_blk; i++) {
        /* Get current "crystal" position in array */
        cur_view = i * nprojs;
        itmp = 0;
        for (j = 0; j < nprojs; j++) {
          if (j == 0) {
            if (i == 0) fprintf(fptr, "%fF", crys_inter[cur_view + j]);
            else fprintf(fptr, ", \n%fF", crys_inter[cur_view + j]);
          } else if (itmp < _trans_crys_per_blk) {
            fprintf(fptr, ",  %fF", crys_inter[cur_view + j]);
          } else {
            fprintf(fptr, ", \n  %fF", crys_inter[cur_view + j]); 
            itmp = 0;
          }
          itmp++;
        }
      }
      fclose(fptr);
        
      /* Output the geometric profile */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_geometric.txt");
      /* Open the file by just doing a write with "wt" */
      fptr = fopen(str0, "wt");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening geometric profile text file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE);
      }
      sprintf(ErrBuf, "Writing geometric profile data as text - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      itmp = 0;
      for (i = 0; i < nprojs; i++) {
        if (i == 0) {
          fprintf(fptr, "%fF", crys_avg[i]);
        } else if (itmp < _trans_crys_per_blk) {
          fprintf(fptr, ",  %fF", crys_avg[i]); 
        } else {
          fprintf(fptr, ", \n  %fF", crys_avg[i]); 
          itmp = 0;
        }
        itmp++;
      }
      fclose(fptr);
    }
    
    if (_debug & DEBUG_COMP_NORM) {
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(SUCCESS);
    }
    
    /* For now do this "here" - adjust end planes to avoid BIG offsets */
    /*
    faxial_avg[0] = (2.0F * faxial_avg[2]) - faxial_avg[4];
    if (faxial_avg[0] <= 0.0F) faxial_avg[0] = 1.0F;
    faxial_avg[1] = (2.0F * faxial_avg[3]) - faxial_avg[5];
    if (faxial_avg[1] <= 0.0F) faxial_avg[1] = 1.0F;
    faxial_avg[_max_Z - 1] = (2.0F * faxial_avg[_max_Z - 3]) - faxial_avg[_max_Z - 5];
    if (faxial_avg[_max_Z - 1] <= 0.0F) faxial_avg[_max_Z - 1] = 1.0F;
    faxial_avg[_max_Z - 2] = (2.0F * faxial_avg[_max_Z - 4]) - faxial_avg[_max_Z - 6];
    if (faxial_avg[_max_Z - 2] <= 0.0F) faxial_avg[_max_Z - 2] = 1.0F;
    */
    
    /* Get time for "next" histogramming */
    time(&t1);
   
    /* Now calculate the normalization for current span/ring difference */
    sprintf(ErrBuf, "Generating normalization from components.");
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Check for an "input" sinogram */
    //if (_norm_sino_in) {
      /* Clear the sinograms */
      for (i = 0; i < num_sinos; i++) {   
        ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
        tmp_ptr = &cur_sino[i * tot_sino_size];
        for (j = 0; j < _tot_Z; j++) {
          fzero(ftmp_ptr, sino_size);
          izero(tmp_ptr, sino_size);
          ftmp_ptr += sino_size;
          tmp_ptr += sino_size;
        }
      }
    //}
    /* Fill in the axial offset arrays */
    ftmp_ptr = fsino;
    tmp_ptr = cur_sino;
    
    /* Let's do this "differently" */
    if (FALSE) {
    /* Get the axial offset */
    for (ay = 0; ay < _axial_crys; ay++) {
      for (by = 0; by < _axial_crys; by++) {
        /* Get offset into axial plane histogram */
        if ((ay - by) >= 0) {
            axial_offset = (ay << axial_shft) + by;
            //axial_offset = (ay * _axial_crys) + by;
          } else {
            axial_offset = (by << axial_shft) + ay;
            //axial_offset = (by * _axial_crys) + ay;
        }
        ssrb_pl = ay + by;                  /* Get SSRB plane value */    
        if (_bin_type == SSRB) {
          if (_span == 1) ssrb_pl /= 2;     /* Check for directs only */
          del_off = ay - by;                /* Get ring diff */
          if (del_off < 0) del_off *= -1;   /* Absolutely */ 
          if (del_off <= _max_rd) {
            itmp = ssrb_pl * sino_size;     /* Set sinogram offset (plane) */ 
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
            del_off = ssrb_pl - ((_max_Z - z_elems[del_axis]) / 2);
            if (cur_axis < 0) {
              /* Set sinogram offset for negative axis */
              itmp = del_off + del_z[del_axis] + z_elems[del_axis];
            } else {
              /* Set sinogram offset */
              itmp = del_off + del_z[del_axis];
            }
            itmp *= sino_size;  /*  include sino size */ 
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
              itmp = del_off + del_z[del_axis] + z_elems[del_axis];
            } else {
              /* Set sinogram offset */
              itmp = del_off + del_z[del_axis];
            }
            itmp *= sino_size;  /*  include sino size */ 
          } 
        }
        
        /* Get the transaxial offset */
        itmpB = ((_crys_per_ring * 3) / 4);            /* Get starting crystals */
        /* "Fix" the intrinsic rotation due to block positioning */
        itmpB += _intrinsic_crystal_offset; 
        if (itmpB >= _crys_per_ring) itmpB -= _crys_per_ring;
        if (itmpB < 0) itmpB += _crys_per_ring;         /*   or the "other" way */
        itmpA = itmpB + 1;
        for (i = 0; i < nangs; i++) {
          ax = itmpA;                              /* Get starting crystals */
          bx = itmpB;
          for (j = 0; j < _crys_per_ring - 1; j++) {
            if (ax >= _crys_per_ring) ax -= _crys_per_ring; /* Get "correct" crystal */
            if (ax < 0) ax += _crys_per_ring;               /* Get "correct" crystal */
            if (bx >= _crys_per_ring) bx -= _crys_per_ring; /* Get "correct" crystal */
            if (bx < 0) bx += _crys_per_ring;               /* Get "correct" crystal */
    
            /* fprintf(stdout, "%d %d %d %d\n", j, i, ax, bx); */
    
            /* Do ONLY the selected range of projection elements */
            if ((j >= (del_trim - 1)) && (j < (_crys_per_ring - del_trim - 1))) {
              cur_pr = j - del_trim + 1;
              /*
              fprintf(stdout, " Angle: %d  proj: %d  ax: %d  bx: %d.\n", 
                              i, cur_pr, ax, bx);
              */
              /* Add norm value to others */
              //ftmp_ptr[itmp + (i * nprojs) + cur_pr] += ((fcrys_hist[(ay * _crys_per_ring) + ax] * 
              //                  fcrys_hist[(by * _crys_per_ring) + bx]) * 
              //                  faxial_avg[sino_offset[axial_offset]]);
              ftmp_ptr[itmp + (i * nprojs) + cur_pr] += ((fcrys_hist[(ay * _crys_per_ring) + ax] * 
                                fcrys_hist[(by * _crys_per_ring) + bx]));
            }
            if (((j / 2) * 2) == j) {
              ax++;
            } else {
              bx--;
            }
    
          }
          /* Increment crystal values for next angle */
          itmpA++;
          itmpB++;
        }
      }
    }
    } /* End of "FALSE" */
    
    /* This is MUCH better now */
    for (ay = 0; ay < _axial_crys; ay++) {
      for (by = ay; by < _axial_crys; by++) {
        /* Do a "quick" check on the ring difference */
        itmp = ay - by;
        if ((itmp <= _max_rd) && (-itmp <= _max_rd)) {
          for (ax = 0; ax < _crys_per_ring; ax++) {
            /* "Direct" axis needs to process ONLY a "single" set of transaxial LORs */
            if (ay == by) bx_start = ax;
            else bx_start = 0;
            for (bx = bx_start; bx < _crys_per_ring; bx++) {
              /* Do ONLY for "different" transaxial crystals */
              if (ax != bx) {
                r_theta = -1L;
                /* Get offsets */
                Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                         &calc_proj, &calc_theta, &calc_ring_diff);
                /* Sinogram position */
                itmp = calc_proj + nprojs_d2;
                if ((itmp >= 0) && (itmp < nprojs)) {
                  if ((calc_theta >= 0) && (calc_theta < nangs)) {
                    itmp += (calc_theta * nprojs);
                    r_theta = (int) itmp;
                  }
                }
      
                if (r_theta != -1) {
                  /* Get axial offset */
                  Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                  /* Get offset into axial plane histogram */
                  if ((ay - by) == calc_ring_diff) {
                    itmp = (ay << axial_shft) + by;
                    axial_offset = (ay * _axial_crys) + by;
                  } else {
                    itmp = (by << axial_shft) + ay;
                    axial_offset = (by * _axial_crys) + ay;
                  }
                  sino_ptr = sino_offset[itmp];         /* Get axial offset */
                  if (sino_ptr != -1) { 
                    sino_ptr *= sino_size;
                    if ((sino_ptr >= 0) && (sino_ptr < tot_sino_size)) {
                      //itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                      //itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                      /* Get correction factor */
                      //itmp = calc_proj + nprojs_d2;
                      /* Get current "crystal" position in array */
                      //cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                      /* Get efficiencies correction */
                      rtmp = (fcrys_hist[(ay * _crys_per_ring) + ax] * 
                                        fcrys_hist[(by * _crys_per_ring) + bx]);
                      ftmp_ptr[sino_ptr + r_theta] += rtmp;
                      tmp_ptr[sino_ptr + r_theta]++;
                    }
                  }
                }
              }
            }
          } 
        }
      }
    }
    /* Correct efficiency sinogram for # of LORs */
    for (i = 0; i < num_sinos; i++) {
      ftmp_ptr = &fsino[i * tot_sino_size];
      tmp_ptr = &cur_sino[i * tot_sino_size];
      for (j = 0; j < tot_sino_size; j++) {
        *ftmp_ptr = (*ftmp_ptr / (float) *tmp_ptr);
        //*ftmp_ptr = 1.0F;
        ftmp_ptr++;
        tmp_ptr++;
      }
    }
    
    if (FALSE) {        /* Diasble component "corrections" */
    /* Clear "average" sinogram */
    fzero(avg_sino, (2 * sino_size));
    /* Now "correct" for the number of axial LORs */
    for (i = 0; i < num_sinos; i++) {
      /* Clear "axis" average */
      savg = 0.0F;
      for (j = 0; j < _nAxes; j++) {
        /* Clear "axis" count */
        scnts = 0.0F;
        itmpA = del_z[j];
        for (k = 0; k < z_elems[j]; k++) {
          /* Set pointers to sinos */
          itmp = (i * tot_sino_size) + ((del_z[j] + k) * sino_size);
          ftmp_ptr = &fsino[itmp];
          tmp_ptr = &cur_sino[itmp];
          /* Clear counts */
          scnts_tmp = 0.0F;
          for (l = 0; l < sino_size; l++) {
            rtmp = (float) *tmp_ptr;
            if (rtmp != 0.0F) *ftmp_ptr = (*ftmp_ptr / rtmp);
            else *ftmp_ptr = 1.0F;
            scnts_tmp += *ftmp_ptr;
            avg_sino[l] += *ftmp_ptr;
            ftmp_ptr++;
            tmp_ptr++;
          }
          /* Get average per plane and save it */
          scnts_tmp = (scnts_tmp / (float) sino_size);
          axial_prompt[itmpA + k] = scnts_tmp;
          /* Add it to "axis" count */
          scnts += scnts_tmp;
        }
        /* Get average per "axis", add it "total" and "normalize" axis to average */
        scnts = (scnts / (float) z_elems[j]);
        savg += scnts;
        if (scnts != 0.0F) scnts = (1.0F / scnts);
        else scnts = 1.0F;
        for (k = 0; k < z_elems[j]; k++) {
          rtmp = axial_prompt[itmpA + k];
          rtmp *= scnts;
          /* "Fix" axial correction */
          if (rtmp != 0.0F) faxial_avg[itmpA + k] = (faxial_avg[itmpA + k] * rtmp);
          else faxial_avg[itmpA + k] = 1.0F;
        }
        /* Save current axis "count" */
        axial_prompt[itmpA] = scnts;
        /* Check for "negative" axis */
        if (j != 0) {
          /* Clear "axis" count */
          scnts = 0.0F;
          itmpA = del_z[j] + z_elems[j];
          for (k = 0; k < z_elems[j]; k++) {
            /* Set pointers to sinos */
            itmp = (i * tot_sino_size) + ((del_z[j] + z_elems[j] + k) * sino_size);
            ftmp_ptr = &fsino[itmp];
            tmp_ptr = &cur_sino[itmp];
            /* Clear counts */
            scnts_tmp = 0.0F;
            for (l = 0; l < sino_size; l++) {
              rtmp = (float) *tmp_ptr;
              if (rtmp != 0.0F) *ftmp_ptr = (*ftmp_ptr / rtmp);
              else *ftmp_ptr = 1.0F;
              scnts_tmp += *ftmp_ptr;
              avg_sino[l] += *ftmp_ptr;
              ftmp_ptr++;
              tmp_ptr++;
            }
            /* Get average per plane and save it */
            scnts_tmp = (scnts_tmp / (float) sino_size);
            axial_prompt[itmpA + k] = scnts_tmp;
            /* Add it to "axis" count */
            scnts += scnts_tmp;
          }
          /* Get average per "axis", add it "total" and "normalize" axis to average */
          scnts = (scnts / (float) z_elems[j]);
          savg += scnts;
          if (scnts != 0.0F) scnts = (1.0F / scnts);
          else scnts = 1.0F;
          for (k = 0; k < z_elems[j]; k++) {
            rtmp = axial_prompt[itmpA + k];
            rtmp *= scnts;
            /* "Fix" axial correction */
            if (rtmp != 0.0F) faxial_avg[itmpA + k] = (faxial_avg[itmpA + k] * rtmp);
            else faxial_avg[itmpA + k] = 1.0F;
          }
          /* Save current axis "count" */
          axial_prompt[itmpA] = scnts;
        }
      }
      /* Get average across axes */
      savg = (savg / (float) ((2 * (_nAxes - 1)) + 1));
      /* "Normalize" across axes */
      for (j = 0; j < _nAxes; j++) {
        itmp = del_z[j];
        rtmp = axial_prompt[itmp] * savg;
        for (k = 0; k < z_elems[j]; k++) {
          if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
          else faxial_avg[itmp + k] = 1.0F;
        }
        /* Check for "negative" axis */
        if (j != 0) {
          itmp = del_z[j] + z_elems[j];
          rtmp = axial_prompt[itmp] * savg;
          for (k = 0; k < z_elems[j]; k++) {
            if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
            else faxial_avg[itmp + k] = 1.0F;
          }
        }
      }
    }
    /* "Correct" crystal interference and geometric correction */
    /* Clear "average" profile */
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = 0.0F;
    }
    /* Find average profile */
    for (i = 0; i < nangs; i++) {
      itmp = i * nprojs;
      for (j = 0; j < nprojs; j++) {
        crys_inter_prompt[j] += avg_sino[itmp + j];
      }
    }
    rtmp = (float) nangs;
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = (crys_inter_prompt[i] / rtmp);
    }
    /* Find "average" sinogram */
    ftmp_ptr = &avg_sino[sino_size];
    for (i = 0; i < nangs; i++) {
      itmp = i * nprojs;
      for (j = 0; j < nprojs; j++) {
        if (crys_inter_prompt[j] != 0.0F) {
          ftmp_ptr[itmp + j] = (avg_sino[itmp + j] / crys_inter_prompt[j]);
        } else {
          ftmp_ptr[itmp + j] = 1.0F;
        }
      }
    }
    
    /* Clear crystal interference array */
    for (i = 0; i < study_inter_cnt; i++) {
      crys_inter_delay_prompt[i] = 0.0F;
    }
    /* Calculate the crystal interference pattern and average */
    for (i = 0; i < nangs; i++) {
      /* Get current "crystal" position in array */
      cur_view = (i % _trans_crys_per_blk) * nprojs;
      itmp = i * nprojs;
      for (j = 0; j < nprojs; j++) {
        crys_inter_delay_prompt[cur_view + j] += ftmp_ptr[itmp + j];
      }
    }
    /* Make it the "average" */
    rtmp = (float) nangs / (float) _trans_crys_per_blk;
    for (i = 0; i < study_inter_cnt; i++) {
      crys_inter_delay_prompt[i] = (crys_inter_delay_prompt[i] / rtmp);
      /* "Correct" crystal interference correction */
      if (crys_inter_delay_prompt[i] != 0.0F) crys_inter[i] = 
                                                (crys_inter[i] * crys_inter_delay_prompt[i]);
      else crys_inter[i] = 1.0F;
    }
    
    /* Check for output of component norm into binary data file */
    if (_debug & DEBUG_COMP_NORM) {
      /* Setup drive and directory */
      if (_local) {
          strcpy(str0, _ldrive);
          strcat(str0, _test_dir);
          strcat(str0, "debug_crys_inter_corr.dat");
      } else {
          strcpy(str0, _base_output_filename);
          strcat(str0, "_crys_inter_corr.dat");
      }
      /* Open the file by just doing a write with "wb" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening debug crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing debug crystal interference data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                       study_inter_cnt, fptr);
      if (rtn_cnt != study_inter_cnt) {
        sprintf(ErrBuf, "Error writing debug crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
    }
    
    
    /* Correct "average" sinogram for crystal interference pattern and 
         calculate correction for geometry */
    sprintf(ErrBuf, "Calculating geometric correction.");
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Clear geometric profile */
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = 0.0F;
    }
    for (i = 0; i < nangs; i++) {
      itmp = i * nprojs;
      /* Get current "crystal" position in array */
      cur_view = (i % _trans_crys_per_blk) * nprojs;
      for (j = 0; j < nprojs; j++) {
        if (crys_inter[cur_view + j] != 0.0F) {
          crys_inter_prompt[j] += (avg_sino[itmp + j] / crys_inter_delay_prompt[cur_view + j]);
        } else {
          crys_inter_prompt[j] += 1.0F;
        }
      }
    }
    savg = 0.0;
    rtmp = (float) nangs;
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = (crys_inter_prompt[i] / rtmp);
      savg += crys_inter_prompt[i];
    }
    /* Find the average */
    savg = (savg / (float) nprojs);
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = (crys_inter_prompt[i] / savg);
      /* "Correct" geometric correction */
      if (crys_inter_prompt[i] != 0.0F) crys_avg[i] = 
                                                (crys_avg[i] * crys_inter_prompt[i]);
      else crys_avg[i] = 1.0F;
    }
    /* Check for output of component norm into binary data file */
    if (_debug & DEBUG_COMP_NORM) {
      /* Setup drive and directory */
      if (_local) {
          strcpy(str0, _ldrive);
          strcat(str0, _test_dir);
          strcat(str0, "debug_geo_corr.dat");
      } else {
          strcpy(str0, _base_output_filename);
          strcat(str0, "_geo_corr.dat");
      }
      /* Open the file by just doing a write with "wb" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening debug geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE);
      }
      fprintf(stdout, "Writing debug geometric profile data - %s.\n", str0);
      rtn_cnt = fwrite((char *) crys_avg, sizeof(float), 
                       nprojs, fptr);
      if (rtn_cnt != nprojs) {
        sprintf(ErrBuf, "Error writing debug geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
    }
    
    
    /* Output "corrected" crystal axial geometric components, if needed */
    if (_debug & DEBUG_COMP_NORM) {
      /* Setup drive and directory */
      if (_local) {
          strcpy(str0, _ldrive);
          strcat(str0, _test_dir);
          strcat(str0, "debug_crys_axial_geo_corr.dat");
      } else {
          strcpy(str0, _base_output_filename);
          strcat(str0, "_crys_axial_geo_corr.dat");
      }
      /* Open the file by just doing a write with "wb" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening crystal axial geometric file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing debug crystal axial geometric data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      //rtn_cnt = fwrite((char *) faxial_avg, sizeof(float), 
      //                 axial_crys_sq, fptr);
      rtn_cnt = fwrite((char *) faxial_avg, sizeof(float), 
                       _tot_Z, fptr);
      //if (rtn_cnt != axial_crys_sq) {
      if (rtn_cnt != _tot_Z) {
        sprintf(ErrBuf, "Error writing crystal axial geometric file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
    }
    
    }   /* End of "FALSE" for component "corrections" */
    
    /* Check for output of detector efficiency norm into file */
    if ((_debug & DEBUG_COMP_NORM) && (_eff_ptr != NULL)) {
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, det_norm_file);
      sprintf(ErrBuf, "Opening detector eff norm file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      /* Open the file by just doing a write with "w+b" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening detector eff norm file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE);
      }
      sprintf(ErrBuf, "Writing detector eff norm data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      /* Output each detector efficiency sinogram */
      for (i = 0; i < num_sinos; i++) {   
        ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
        for (j = 0; j < _tot_Z; j++) {
          rtn_cnt = fwrite(ftmp_ptr, sizeof(float), sino_size, fptr);
          if (rtn_cnt != sino_size) {       /* A "real" problem now */
            sprintf(ErrBuf, "Error writing detector eff norm file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            fclose(fptr);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
          ftmp_ptr += sino_size;
        }
      }
      fclose(fptr);  
    }
    
    /* "Parallax" correction */
    sprintf(ErrBuf, "Calculating parallax correction.");
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    Setup_Model_Radial_Correction(_pModel, nprojs, pmain_hdr->lld, pmain_hdr->uld, 
                                  pl_src, FALSE, FALSE);
    /* Output the inverted parallax profile */
    strcpy(str0, _base_output_filename);
    strcat(str0, "_parallax.dat");
    /* Open the file by just doing a write with "w+b" */
    fptr = fopen(str0, "wb");     /* Open the file */
    if (fptr == NULL) {                   /* A "real" problem now */
      sprintf(ErrBuf, "Error opening parallax correction file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE);
    }
    sprintf(ErrBuf, "Writing parallax correction data - %s.", str0);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    rtn_cnt = fwrite((char *) pl_src, sizeof(float), nprojs, fptr);
    if (rtn_cnt != nprojs) {                   /* A "real" problem now */ 
      sprintf(ErrBuf, "Error writing parallax correction file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf); 
      fprintf(stderr, "%s\n", ErrBuf);
      fclose(fptr);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE); 
    }
    fclose(fptr);
    
    /* Now "correct" for geometry and compute actual norm */
    for (i = 0; i < num_sinos; i++) {
      smin = LARGEF;              /* Reset all min, max, etc. */
      smax = NLARGEF;
      scnts = 0.0F;
      savg = 0.0F;
      for (ii = 0; ii < _nAxes; ii++) {
        itmp = del_z[ii];
        ftmp_ptr = &fsino[(i * tot_sino_size) + (itmp * sino_size)];   /* Set pointers to sinos */
        for (j = 0; j < z_elems[ii]; j++) {
          scnts_tmp = 0.0F;
          for (k = 0; k < nangs; k++) {
            /* Get current "crystal" position in array */
            cur_view = (k % _trans_crys_per_blk) * nprojs;
            for (l = 0; l < nprojs; l++) {
              rtmp = faxial_avg[itmp] * crys_avg[l] * crys_inter[cur_view + l] * (*ftmp_ptr) * pl_src[l];
              if (rtmp <= 0.0F) rtmp = 0.0F;
              //if (rtmp > MIN_NORM) *ftmp_ptr = 1.0F / rtmp;
              //else *ftmp_ptr = _out_of_bounds_norm;
              if (*ftmp_ptr < smin) smin = *ftmp_ptr;
              if (*ftmp_ptr > smax) smax = *ftmp_ptr;
              scnts_tmp += rtmp;
              *ftmp_ptr = rtmp;
              ftmp_ptr++;
            }
          }
          savg += (scnts_tmp / (float) sino_size);
          scnts += scnts_tmp;
          itmp++;
        }
        if (ii != 0) {
          itmp = del_z[ii] + z_elems[ii];
          ftmp_ptr = &fsino[(i * tot_sino_size) + (itmp * sino_size)];   /* Set pointers to sinos */
          for (j = 0; j < z_elems[ii]; j++) {
            scnts_tmp = 0.0F;
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              for (l = 0; l < nprojs; l++) {
                rtmp = faxial_avg[itmp] * crys_avg[l] * crys_inter[cur_view + l] * (*ftmp_ptr) * pl_src[l];
                if (rtmp <= 0.0F) rtmp = 0.0F;
                //if (rtmp > MIN_NORM) *ftmp_ptr = 1.0F / rtmp;
                //else *ftmp_ptr = _out_of_bounds_norm;
                if (*ftmp_ptr < smin) smin = *ftmp_ptr;
                if (*ftmp_ptr > smax) smax = *ftmp_ptr;
                scnts_tmp += rtmp;
                *ftmp_ptr = rtmp;
                ftmp_ptr++;
              }
            }
            savg += (scnts_tmp / (float) sino_size);
            scnts += scnts_tmp;
            itmp++;
          }
        }
      }
      sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                      smin, smax, scnts, savg);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    } 
    
    nrm_smooth = Gauss;
    /* Run through each "axis" and smooth in the RZ direction */
    if (FALSE) {
    //for (j = 0; j < _Smooth_Iters; j++) {
    //  if (_verbose) fprintf(stdout, "  Iteration %d.\n", j);
      /* Point to the float blank array */
      ftmp_ptr = fsino;
      for (k = 0; k < _nAxes; k++) {
        /* Smooth using a threshold */
        //ErrStr = threshold_convolve_3D(ftmp_ptr, ftmp_ptr, 
        //            nprojs, nangs, z_elems[k], 
        //            nrm_smooth, nrm_smooth, nrm_smooth, 
        //            -1, -1, -1, nrm_smooth_Threshold);
        /* Just smooth */
        ErrStr = convolve_3D(ftmp_ptr, ftmp_ptr, 
                    nprojs, nangs, z_elems[k], 
                    nrm_smooth, NoConvType, NoConvType, 
                    -1, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Move the pointer */
        ftmp_ptr += (z_elems[k] * sino_size);
        /* Check for oblique axis */
        if (k != 0) {
          /* Smooth using a threshold */
          //ErrStr = threshold_convolve_3D(ftmp_ptr, ftmp_ptr, 
          //            nprojs, nangs, z_elems[k], 
          //            nrm_smooth, nrm_smooth, nrm_smooth, 
          //            -1, -1, -1, nrm_smooth_Threshold);
          /* Just smooth */
          ErrStr = convolve_3D(ftmp_ptr, ftmp_ptr, 
                      nprojs, nangs, z_elems[k], 
                      nrm_smooth, NoConvType, NoConvType, 
                      -1, -1, -1);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          }
          /* Move the pointer */
          ftmp_ptr += (z_elems[k] * sino_size);
        }
      }
    }
    
    /* It's just an inversion - scale to "mean" of 1.0 */
    for (i = 0; i < num_sinos; i++) {
      smin = LARGEF;              /* Reset all min, max, etc. */
      smax = NLARGEF;
      scnts = 0.0F;
      savg = 0.0F;
      off_Z = 0;
      for (j = 0; j < nSegs; j++) {
        /* Clear current average count */
        avg_seg_cnt[j] = 0.0F;
        cur_Axis = (j + 1) / 2;     /* Get current axis */
        /* Get # of planes in current segment */
        if (j == 0) cur_Z = _max_Z;
        else cur_Z = z_elems[cur_Axis];
        for (k = 0; k < cur_Z; k++) {
          /* Clear current average count */
          avg_Z_cnt[k] = 0.0F;
          for (l = 0; l < nangs; l++) {
            /* Clear current average count */
            avg_theta_cnt[l] = 0.0F;
            scnts_tmp = 0.0F;
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                            ((off_Z + k) * sino_size) + 
                            (l * nprojs)];
            for (ii = 0; ii < nprojs; ii++) {
              rtmp = *ftmp_ptr;
              if (rtmp <= 0.0F) rtmp = 0.0F;
              if (rtmp < smin) smin = rtmp;
              if (rtmp > smax) smax = rtmp;
              scnts_tmp += rtmp;
              tmp_ptr++;
              ftmp_ptr++;
            }
            /* Calculate "theta" mean and set norm */
            avg_theta_cnt[l] = scnts_tmp / (float) nprojs;
            /* Add to "plane" mean */
            avg_Z_cnt[k] += avg_theta_cnt[l];
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                            ((off_Z + k) * sino_size) + 
                            (l * nprojs)];
            /* Set current theta norms... */
            for (ii = 0; ii < nprojs; ii++) {
              if (avg_theta_cnt[l] > 0.0F) {
                *ftmp_ptr = (*ftmp_ptr / avg_theta_cnt[l]);
              } else {
                *ftmp_ptr = 0.0F;
              }
              if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0F;
              ftmp_ptr++;
            }
          }
          /* Calculate current "plane" mean and set norm */
          avg_Z_cnt[k] = (avg_Z_cnt[k] / (float) nangs);
          /* Add to "segment" mean */
          avg_seg_cnt[j] += avg_Z_cnt[k];
          /* "Fix" norm for all angles */
          for (l = 0; l < nangs; l++) {
            /* Calculate current "theta" norm...  */
            if (avg_Z_cnt[k] > 0.0F) {
              avg_theta_cnt[l] = (avg_theta_cnt[l] / avg_Z_cnt[k]);
            } else {
              avg_theta_cnt[l] = 0.0F;
            }
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                            ((off_Z + k) * sino_size) + 
                            (l * nprojs)];
            /* Set current theta norms... */
            for (ii = 0; ii < nprojs; ii++) {
              *ftmp_ptr = (*ftmp_ptr * avg_theta_cnt[l]);
              if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
              ftmp_ptr++;
            }
          }
        }
        /* Calculate current "segment" mean and set norm */
        avg_seg_cnt[j] = (avg_seg_cnt[j] / (float) cur_Z);
        /* Add to current "sino" mean */
        savg += avg_seg_cnt[j];
        /* "Fix" norm for all planes... */
        for (k = 0; k < cur_Z; k++) {
          /* Calculate current "plane" norm */
          avg_Z_cnt[k] = (avg_Z_cnt[k] / avg_seg_cnt[j]);
          /* Get pointer to current position */
          ftmp_ptr = &fsino[(i * tot_sino_size) + 
                          ((off_Z + k) * sino_size)];
          /* Set current sinogram norms... */
          for (l = 0; l < sino_size; l++) {
            *ftmp_ptr = (*ftmp_ptr * avg_Z_cnt[k]);
            if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
            ftmp_ptr++;
          }
        }
        /* Get "new" offset */
        off_Z += cur_Z;
      }
      /* Calculate current "sinogram" mean and set norm */
      savg = (savg / (float) nSegs);
      /* Zero offset */
      off_Z = 0;
      /* "Fix" norm for all segments */
      for (j = 0; j < nSegs; j++) {
        cur_Axis = (j + 1) / 2;     /* Get current axis */
        /* Get # of planes in current segment */
        if (j == 0) cur_Z = _max_Z;
        else cur_Z = z_elems[cur_Axis];
        /* Calculate current "segment" norm */
        if (savg > 0.0) {
          avg_seg_cnt[j] = avg_seg_cnt[j] / savg;
        } else {
          avg_seg_cnt[j] = 0.0;
        }
        /* Get pointer to current position */
        ftmp_ptr = &fsino[(i * tot_sino_size) + 
                          (off_Z * sino_size)];
        /* Set current segment norms... */
        for (k = 0; k < cur_Z; k++) {
          for (l = 0; l < nangs; l++) {
            for (ii = 0; ii < nprojs; ii++) {
              *ftmp_ptr = (*ftmp_ptr * avg_seg_cnt[j]);
              if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
              ftmp_ptr++;
            }
          }
        }
        /* Get "new" offset */
        off_Z += cur_Z;
      }
    }
    
    
    if (_pblank_info != NULL) {
      sprintf(ErrBuf, "Writing blank sinogram and normalization.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf); 
    } else {
      sprintf(ErrBuf, "Writing normalization.");  
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);  
    }
    /* Output generated norm */
    /* Set subheader to current values */
    /* Data file pointer */
    Update_Data_Pointer(pnorm_info);
    /* Check for sinogram input */
    if (_norm_sino_in) {
      /* Copy the subheader from the input sinogram */
      ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, psub_hdr);
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE);
      }
      /* "Clear" the gating factor */
      gating_factor = 1.0F;
    } else {
      /* Frame start time (start of study = 0) */
      psub_hdr->frame_start = (float) _frame_time / _time_ticks;            
      /*   and time in "frame", both in secs */
      //psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      // DFN 07/29/04 Corrected factor for gating time, yet again
      // DFN 07/19/04 Corrected factor for gating time
      //psub_hdr->frame_duration = (float) _hist_time / _time_ticks;
      // DFN 06/11/03 Added correct support for gating time
      psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      if (_use_gating) {
        if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
        else gating_factor = 1.0F;
      } else {  
        // DFN 07/29/04 Adjust factor for "true" histogramming time
        if (_hist_time > 0) {
          gating_factor = ((float) _cur_time / (float) _hist_time);
        } else {
          gating_factor = 1.0F;
        }
      }
      // DFN 06/11/03 Added correct support for gating time 
      /*
      if (_use_gating) {
        psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      } else {
        psub_hdr->frame_duration = (float) _hist_time / _time_ticks;
      }
      */
      /* Store "current" absolute bed position */
      psub_hdr->bed_offset = _horiz_bed_pos;
      psub_hdr->end_bed_offset = _horiz_bed_pos;      /* Static bed position */
      psub_hdr->vertical_bed_offset = _vert_bed_pos;
      /* Store prompts, delays, and trues counters */
      psub_hdr->prompts = _prompt_counter;
      psub_hdr->delays = _delay_counter;
      psub_hdr->trues = _true_counter;
      /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
      psub_hdr->unhist_prompts = _unhist_prompt_counter;
      psub_hdr->unhist_delays = _unhist_delay_counter;
      psub_hdr->unhist_trues = _unhist_true_counter;
      /* Check prompts "total" */
      if ((_prompt_counter + _unhist_prompt_counter) > _prompt_counts_total) {
        _prompt_counts_total = (_prompt_counter + _unhist_prompt_counter);
      }
      psub_hdr->raw_prompts = _prompt_counts_total;
      /* Make sure that the CC delays are >= total */
      if ((_delay_counter + _unhist_delay_counter) > _delay_counts_total) {
        _delay_counts_total = (_delay_counter + _unhist_delay_counter);
      }
      psub_hdr->raw_delays = _delay_counts_total;
      psub_hdr->raw_trues = _prompt_counts_total - _delay_counts_total;
      /* DFN 05/13/03 Added support for prompt/delay rates */
      psub_hdr->prompts_rate = _prompt_rate;
      psub_hdr->delays_rate = _delay_rate;
      /* Check for singles being present */
      if (_singles_present) {
        /* Set number of singles rates in array */
        pmain_hdr->number_of_singles = _tot_blks;
        psub_hdr->number_of_singles = _tot_blks;
        /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
        /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
        //if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA */
        //  rtmp = _lambda * psub_hdr->frame_duration;
        //  if (rtmp == 0.0F) rtmp = 1.0F;
        //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
        //} else {
        //  rtmp = 1.0F;
        //}
        /* Store "mean" value for each block and clear them */
        for (i = 0; i < _tot_blks; i++) {
          if (singles_samples[i] > 0) {
            psub_hdr->singles[i] = (singles[i]) / 
                                   (float) singles_samples[i];
          } else {
            psub_hdr->singles[i] = 0.0;
          }
          /* Do the "raw" singles as well */
          if (raw_singles_samples[i] > 0) {
            psub_hdr->raw_singles[i] = (raw_singles[i]) / 
                                       (float) raw_singles_samples[i];
          } else {
            psub_hdr->raw_singles[i] = 0.0;
          }
        }
      } else {
        /* Set number of singles rates in array to "0" */
        pmain_hdr->number_of_singles = 0;
        psub_hdr->number_of_singles = 0;
      }
    }
    /* Check and calculate decay factor */       
    if (_lambda != 0.0) {
      /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
      rtmp = _lambda * psub_hdr->frame_duration;
      if (rtmp == 0.0F) {
        sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);
      }
      decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                     (1.0F - (float) exp(-rtmp));
      psub_hdr->decay_correction = decay_factor;
    } else {
      decay_factor = 1.0F;
      psub_hdr->decay_correction = 1.0F;
    }
    /* Get the scale factor - normalization SHOULD NOT have a scale factor, except for "span" */
    itmp = 0;
    itmpA = _axial_crys;
    itmpB = (_span + 1) / 2;
    for (i = 0; i < itmpB; i++) {
      if (i == 0) itmp += itmpA;
      else itmp += (2 * itmpA);
      itmpA--;
    }
    psub_hdr->scale_factor = ((float) ((3 * _axial_crys) - 2) / (float) itmp) * direct_corr;
    // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
    psub_hdr->scale_factor *= (decay_factor * gating_factor);
    
    /* Update "blank" headers, if needed */
    if (_pblank_info != NULL) {
      /* Data file pointer */
      Update_Data_Pointer(_pblank_info);
      /* Check for sinogram input */
      if (_norm_sino_in) {
        /* Copy the subheader from the input sinogram */
        ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, &_pblank_info->sub_hdr);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE);
        }
      } else {
        /* Frame start time (start of study = 0) */
        _pblank_info->sub_hdr.frame_start = (float) _frame_time / _time_ticks;            
        /*   and time in "frame", both in secs */
        //_pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        // DFN 07/29/04 Corrected factor for gating time, yet again
        // DFN 07/19/04 Corrected factor for gating time
        //_pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
        // DFN 06/11/03 Added correct support for gating time
        _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        if (_use_gating) {
          if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
          else gating_factor = 1.0F;
        } else {  
          // DFN 07/29/04 Adjust factor for "true" histogramming time
          if (_hist_time > 0) {
            gating_factor = ((float) _cur_time / (float) _hist_time);
          } else {
            gating_factor = 1.0F;
          }
        }
        // DFN 06/11/03 Added correct support for gating time 
        /*
        if (_use_gating) {
          _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        } else {
          _pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
        }
        */
        /* Store "current" absolute bed position */
        _pblank_info->sub_hdr.bed_offset = _horiz_bed_pos;
        _pblank_info->sub_hdr.end_bed_offset = _horiz_bed_pos;      /* Static bed position */
        _pblank_info->sub_hdr.vertical_bed_offset = _vert_bed_pos;
        /* Store prompts, delays, and trues counters */
        _pblank_info->sub_hdr.prompts = _prompt_counter;
        _pblank_info->sub_hdr.delays = _delay_counter;
        _pblank_info->sub_hdr.trues = _true_counter;
        /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
        _pblank_info->sub_hdr.unhist_prompts = _unhist_prompt_counter;
        _pblank_info->sub_hdr.unhist_delays = _unhist_delay_counter;
        _pblank_info->sub_hdr.unhist_trues = _unhist_true_counter;
        _pblank_info->sub_hdr.raw_prompts = _prompt_counts_total;
        _pblank_info->sub_hdr.raw_delays = _delay_counts_total;
        _pblank_info->sub_hdr.raw_trues = _prompt_counts_total - _delay_counts_total;
        /* DFN 05/13/03 Added support for prompt/delay rates */
        _pblank_info->sub_hdr.prompts_rate = _prompt_rate;
        _pblank_info->sub_hdr.delays_rate = _delay_rate;
        /* Check and calculate decay factor */       
        if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
          rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
          if (rtmp == 0.0F) {
            sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
          decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                         (1.0F - (float) exp(-rtmp));
          _pblank_info->sub_hdr.decay_correction = decay_factor;
        } else {
          decay_factor = 1.0F;
          _pblank_info->sub_hdr.decay_correction = 1.0F;
        }
        /* Get the scale factor - normalization SHOULD NOT have a scale factor, except for "span" */
        itmp = 0;
        itmpA = _axial_crys;
        itmpB = (_span + 1) / 2;
        for (i = 0; i < itmpB; i++) {
          if (i == 0) itmp += itmpA;
          else itmp += (2 * itmpA);
          itmpA--;
        }
        _pblank_info->sub_hdr.scale_factor = ((float) ((3 * _axial_crys) - 2) / (float) itmp) * direct_corr;
        // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration"
        _pblank_info->sub_hdr.scale_factor *= (gating_factor / _randoms_scale_factor);
        /* Check for singles being present */
        if (_singles_present) {
          /* Set number of singles rates in array */
          _pblank_info->main_hdr.number_of_singles = _tot_blks;
          _pblank_info->sub_hdr.number_of_singles = _tot_blks;
          /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
          /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
          //if (_lambda != 0.0) {
            /* This is the "counts average" approach, based on NEMA */
          //  rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
          //  if (rtmp == 0.0F) rtmp = 1.0F;
          //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
          //} else {
          //  rtmp = 1.0F;
          //}
          /* Store "mean" value for each block and clear them */
          for (i = 0; i < _tot_blks; i++) {
            if (singles_samples[i] > 0) {
              _pblank_info->sub_hdr.singles[i] = (singles[i]) / 
                                                 (float) singles_samples[i];
            } else {
              _pblank_info->sub_hdr.singles[i] = 0.0;
            }
            /* Do the "raw" singles as well */
            if (raw_singles_samples[i] > 0) {
              _pblank_info->sub_hdr.raw_singles[i] = (raw_singles[i]) / 
                                         (float) raw_singles_samples[i];
            } else {
              _pblank_info->sub_hdr.raw_singles[i] = 0.0;
            }
          }
          /* Check for deadtime correction - singles SHOULD be available */
          /* Check for global estimate */
          if (_deadtime_type == GlobalSinglesEst) {
            /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
            /* Compute deadtime correction using non-paralyzable model */
            _pblank_info->sub_hdr.deadtime_correction = 
                      Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
            /* Deadtime correction should always be >= 1.0F */
            if (_pblank_info->sub_hdr.deadtime_correction < 1.0F) 
                                      _pblank_info->sub_hdr.deadtime_correction = 1.0;
            /* Put deadtime correction into current scale factor */
            _pblank_info->sub_hdr.scale_factor *= _pblank_info->sub_hdr.deadtime_correction;
          }
        } else {
          /* Set number of singles rates in array to "0" */
          _pblank_info->main_hdr.number_of_singles = 0;
          _pblank_info->sub_hdr.number_of_singles = 0;
        }
      }
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      for (j = 0; j < num_sinos; j++) {
        lmin = MAX_POS_INT32;                /* Minimum value in blank frame */
        lmax = MAX_NEG_INT32;                /* Maximum value in blank frame */
        blmin = LARGEF;                      /* Minimum value in blank frame */
        blmax = NLARGEF;                     /* Maximum value in blank frame */
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        for (k = 0; k < _tot_Z; k++) {
          /* Output each blank sinogram, if needed */
          if (_pblank_info != NULL) {
            /* Get pointer to current sinogram */
            ftmp_ptr = &fsino[((((i * num_sinos) + j) * _tot_Z) + k) * 
                               sino_size];
            /* Check for remapping */
            if (_remap) {
              remap_sinogram((char *) ftmp_ptr, PROC_FLOAT);
              ftmp_ptr = _remap_fsino;
              /* Check for min and max in this plane */
              for (l = 0; l < out_sino_size; l++) {
                if (ftmp_ptr[l] < blmin) blmin = ftmp_ptr[l];     /* Minimum? */
                if (ftmp_ptr[l] > blmax) blmax = ftmp_ptr[l];     /* Maximum? */
              }
              /* Output each blank sinogram */
              ErrStr = Data_Write(_pblank_info, (char *) ftmp_ptr, 
                                  PROC_FLOAT, (unsigned int) out_sino_size);
            } else {
              /* Check for min and max in this plane */
              for (l = 0; l < out_sino_size; l++) {
                if (ftmp_ptr[l] < blmin) blmin = ftmp_ptr[l];     /* Minimum? */
                if (ftmp_ptr[l] > blmax) blmax = ftmp_ptr[l];     /* Maximum? */
              }
              /* Output each blank sinogram */
              ErrStr = Data_Write(_pblank_info, (char *) ftmp_ptr, 
                                  PROC_FLOAT, (unsigned int) out_sino_size);
            }
            /* Check for errors */        
            if (ErrStr != NULL) {
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
              fprintf(stderr, "%s\n", ErrStr);
              /* Free any arrays that have been created */
              free_comp_norm_data(&comp_norm_data);
              return(FAILURE);
            }
          }
          /* Get pointer to current sinogram */
          ftmp_ptr = &fsino[((((i * num_sinos) + j) * _tot_Z) + k) * 
                             sino_size];
          for (l = 0; l < sino_size; l++) {
            rtmp = ftmp_ptr[l];
            if (rtmp > MIN_NORM) rtmp = (1.0F / rtmp);
            else rtmp = _out_of_bounds_norm;
            ftmp_ptr[l] = rtmp;
          }
          /* Check for remapping */
          if (_remap) {
            remap_sinogram((char *) ftmp_ptr, PROC_FLOAT);
            ftmp_ptr = _remap_fsino;
          }
          /* Check for min and max in this plane */
          for (l = 0; l < out_sino_size; l++) {
            if (ftmp_ptr[l] < frmin) frmin = ftmp_ptr[l];     /* Minimum? */
            if (ftmp_ptr[l] > frmax) frmax = ftmp_ptr[l];     /* Maximum? */
          }
          /* Output each "float" sinogram */
          ErrStr = Data_Write(pnorm_info, (char *) ftmp_ptr, 
                              PROC_FLOAT, (unsigned int) out_sino_size);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
        }
        /* "frame" done, so update "header" for blank, if needed */
        if (_pblank_info != NULL) {
          _pblank_info->sub_hdr.minimum = blmin / _randoms_scale_factor;           /* Minimum value in frame */
          _pblank_info->sub_hdr.maximum = blmax / _randoms_scale_factor;           /* Maximum value in frame */
          // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
          /* "frame" done, so update "header" */
          ErrStr = Frame_End(_pblank_info, 
                             _frame_count, local_events[j], _output_gating_bin, _bed);
          
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          } 
        }
        psub_hdr->minimum = frmin;             /* Minimum value in frame */
        psub_hdr->maximum = frmax;             /* Maximum value in frame */
        /* "frame" done, so update "header" for normalization */
        /*   Check for input Blank sinogram... */
        if (_norm_sino_in) {
          ErrStr = Frame_End(pnorm_info, 
                             _input_frame, _input_event, _input_gate, _input_bed);
        } else {
          // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
          /* "frame" done, so update "header" */
          ErrStr = Frame_End(pnorm_info, 
                             _frame_count, local_events[j], _output_gating_bin, _bed);
        }
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE);
        }
      }
    }

    
    /* Get time for writing normalization */
    time(&t2);
    del_t = difftime(t2, t1);
    sprintf(ErrBuf, " Normalization writing time: %f secs.", del_t);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    /* Free any arrays that have been created */
    free_comp_norm_data(&comp_norm_data);

    _frame_count++;                   /* Increment frame count */
    
    /* Get time for full normalization processing */
    del_t = difftime(t2, t0);
    sprintf(ErrBuf, " Normalization processing time: %f secs.", del_t);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    return(SUCCESS);
}


/* output_cyl_comp_norm

      This subroutine generates a component-based normalization from a cylinder 
    source based on parameters setup within the main routine. Both SSRB and 
    full 3D normalizations are supported. 

*/

int output_cyl_comp_norm(pHist_Data phist_data, pData_Info pnorm_info)
{
    int i, ii, j, k, l, Errflg, itmp, nprojs, nangs, sino_size, out_sino_size;
    int cur_Z, cur_Axis, nSegs, off_Z, nprojs_d2, nprojs_d4, nprojs_d8;
    int cpr_d2, cpr_d4, cpr_d8;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, ax, ay, bx, by, bx_start, cur_pr;
    int del_off, ssrb_pl, del_axis, cur_axis;
    int tot_crys, study_inter_cnt, itmpA, itmpB, axial_offset, prompt;
    int r_theta, calc_proj, calc_theta, calc_ring_diff, calc_axis, calc_plane_offset;
    int cur_view, skip_hist, local_events[2];
    int nrm_smooth;
    
    int num_sinos, tot_sinos, tot_sino_size, lmin, lmax, ltmp, sino_ptr;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, rtn_cnt, eff_tot;
    int axial_crys_sq;
    
    int *crys_hist=NULL, *axial_avg=NULL, *ltmp_ptr=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    int *axial_geo_prompt=NULL, *axial_geo_delay=NULL;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *sino=NULL, *cur_sino=NULL, *delay_sino=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    
    float pl_src[MAXPROJS];
    float rtmp, smin, smax, scnts, scnts_tmp, savg, frmin, frmax, direct_corr;
    float blmin, blmax, frscale, avg_singles, avg_cfds, decay_factor, gating_factor;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL, *fcrys_hist=NULL, *faxial_avg=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    float *crys_inter_prompt=NULL, *crys_inter_delay=NULL;
    float *axial_prompt=NULL, *axial_delay=NULL;
    float *axial_delay_prompt=NULL, *crys_inter_delay_prompt=NULL;
    float *angle_avg=NULL, *angle_ptr=NULL, *avg_sino=NULL, *axial_geo_delay_prompt=NULL;
    float *axial_crys_hist=NULL, *transaxial_crys_hist=NULL;
    float *blk_crys_hist=NULL, *axial_blk_crys_hist=NULL, *transaxial_blk_crys_hist=NULL;
    
    double del_t;
    time_t t0, t1, t2;
    
    int64_t local_coins, next_coins;
    
    char str0[STRLEN], ErrBuf[STRLEN], *ErrStr;
    
    Comp_Norm_Data comp_norm_data;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL, pin_sub_hdr = NULL;
    
    FILE *fptr;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &pnorm_info->main_hdr;
    psub_hdr = &pnorm_info->sub_hdr;
    pin_sub_hdr = &_plist_info->sub_hdr;
    
    /* Check for internal listmode histogramming */
    if (!_norm_list_done) {
      /* Clear times, etc. Make it look just like the beginning */
      _start_time = -1;                   /* "Clear" start time of acquisition */
      _elapsed_time = -1;                 /* "Clear" elapsed time */
      _hist_time = -1;                    /* "Clear" histogramming time */
      _gate_hist_time = -1;               /* "Clear" gating histogramming time */
      _frame_time = -1;                   /* Frame start time - relative to start */
      _cur_time = -1;                     /* Current time of THIS frame - relative */
      _prev_time = -1;                    /* Previous time */
      //_frame_start = -1;                  /* Frame start time - from user */
      _rollcnt = 0;                       /* Time "rollover" count */
      _first_time_mark = -1;              /* First time mark value */
      _last_time_mark = -1;               /* Last time mark value */
      /* These are for output of dynamic frames */
      _prev_start = -1;                   /* Previous frame start time, */
      _prev_duration = -1;                /*   frame duration, */
      _new_frame_time = -1;               /*   and new frame start time */
      _optical_time = -101;             /*   previous optical switch time. */
      _end_of_frame = FALSE;            /* Clear "end of frame" */
      /* Clear prompts, delays, and trues counters */
      _sync_error_counter = 0L;       /* "sync" error counter */
      _event_counter = 0L;            /* Event counter */
      _rcved_prompts = 0L;            /* Received prompt counter */
      _rcved_delays = 0L;             /* Received delay counter */    
      _prompt_counter = 0L;           /* Prompt counter */
      _delay_counter = 0L;            /* Delay counter */
      _true_counter = 0L;             /* True counter */   
      _unhist_prompt_counter = 0L;    /* Unhistogrammed prompt counter */   
      _unhist_delay_counter = 0L;     /* Unhistogrammed delay counter */   
      _unhist_true_counter = 0L;      /* Unhistogrammed true counter */
      _scatter_counter = 0L;          /* Scatter prompt counter */
      _scatter_delay_counter = 0L;    /* Scatter delays counter */
      _time_counter = 0L;             /* Time counter */
      _tevent_counter = 0L;           /* Total events counter */
      _tbyte_counter = 0L;            /* Total bytes used counter */
      _singles_counter = 0L;          /* Total singles acquired */
      _ptsrc_singles_counter = 0L;    /* Total "ptsrc" singles acquired */
      _event_singles_counter = 0L;    /* Total "coincidence" singles acquired */
      _invalid_crystal_counter = 0L;  /* Invalid crystal event counter */
      _unk_tag_counter = 0L;          /* Unknown tag counter */
      _unk_event_counter = 0L;        /* Unknown event counter */
      _skip_counter = 0L;             /* "Skipped" event counter */
      _unused_counter = 0L;           /* "Unused" event counter */
      _sync_bytes_lost = 0L;          /* Lost bytes due to sync errors */
      /* DFN 05/12/03 Prompt/delay rates */
      _counter_channel = -1;            /* Counter channel */
      _rcved_count = 0L;                /* Received count */
      _prompt_rate = 0L;                /* Prompt rate - averaged over frame */
      _delay_rate = 0L;                 /* Delay rate - averaged over frame */
      _prompt_counts_total = 0L;        /* "Total" of received prompt counts */
      _delay_counts_total = 0L;         /* "Total" of received delay counts */
      _prompt_rcv_count = 0L;           /* Count of received prompt counts */
      _delay_rcv_count = 0L;            /* Count of received delay counts */
      /* DFN 11/12/04  Added support for separate channel counts */
      for (i = 0; i < NUM_RATE_COUNTERS; i++) {
        _channel_prompt_counts_total[i] = 0L;       /* "Total" of received prompt counts by channel */
        _channel_delay_counts_total[i] = 0L;        /* "Total" of received delay counts by channel */
      }
      /* Clear gate variables */
      _all_gates_found = FALSE;                /* Is there a gate present? */
      for (i = 0; i < _available_gates; i++) {
        _gate_found[i] = FALSE;       /* Gate found indicator */
        _cur_gate_bin[i] = 0;         /* Current gate bin */
        _gate_cycle_time[i] = 0;      /* Gate cycle time */
        _next_gate_bin_time[i] = 0;   /* Next gate bin time */
        _gate_bin_time[i] = 0.0;      /* Gate bin time */
        _gate_start_time[i] = 0;      /* Last gate bin time (float) */
      }
    }

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    cpr_d4 = _crys_per_ring / 4;
    cpr_d8 = _crys_per_ring / 8;
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                    /* Get # of projection elements */
    nprojs_d2 = nprojs / 2;                 /*    and 1/2 of projections */
    nprojs_d4 = nprojs / 4;                 /*    and 1/4 of projections */
    nprojs_d8 = nprojs / 8;                 /*    and 1/8 of projections */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                    /*   and # of transaxial angles */
    sino_size = nangs * nprojs;             /*   sinogram size */
    /* Check for remapping */
    if (_remap)  out_sino_size = _remap_sino_size;
    else out_sino_size = sino_size;
    
    sprintf(ErrBuf, "Nprojs: %d  nangs: %d   sino_size: %d.", 
            nprojs, nangs, sino_size);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    
    /* Set local pointers to pointers inside the histogram data 
       structure. This simplies the conversion of this code */
    /* Pointers for Z elements information */
    z_elems = phist_data->z_elems;     /* Number of Z elements per segment */
    del_z = phist_data->del_z;       /* Total of Z elements UP TO segment */
    /* Pointers for crystal and block histograms - normalization stuff
       in particular, the component-based normalization */
    crys_hist = phist_data->crys_hist;   /* Crystal histogram array */
    blk_hist = phist_data->blk_hist;    /* Block histogram array */
    blk_avg = phist_data->blk_avg;     /* "Average" of block histogram array */
    crys_inter = phist_data->crys_inter;  /* Crystal interference array */
    crys_avg = phist_data->crys_avg;    /* "Average" of crystal interference */
    bucket_hist = phist_data->bucket_hist;   /* TX bucket histogram array */
    geom_profile = phist_data->geom_profile;    /* Geometric profile */
    /* Pointers for the "mean" counts for normalization */
    avg_theta_cnt = phist_data->avg_theta_cnt; /* "Average" counts in each theta */
    avg_Z_cnt = phist_data->avg_Z_cnt;     /* "Average" counts in each plane */
    avg_seg_cnt = phist_data->avg_seg_cnt; /* "Average" counts in each segment */
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    r_offset = phist_data->r_offset;    /* Radial offset */
    theta_offset = phist_data->theta_offset;/* Angular offset */
    rt_offset = phist_data->rt_offset;   /* "Both" radial and angular offset */
    sino_offset = phist_data->sino_offset; /* Sinogram offset */
    /* Pointers for singles rates and number of samples */
    ptsrc_corr = phist_data->ptsrc_corr;      /* Point source correction array */
    singles_samples = phist_data->singles_samples; /* Number of singles samples */
    singles = phist_data->singles;         /* Total singles per block */
    raw_singles_samples = phist_data->raw_singles_samples; /* Number of "raw" singles samples */
    raw_singles = phist_data->raw_singles;         /* Total "raw" singles per block */
    deadtime_delays = phist_data->deadtime_delays;  /* Deadtime delays */
    /* Pointers for actual histogramming arrays */
    sino = phist_data->sino;            /* Integer histogram (sinograms) */
    fsino = phist_data->fsino;          /* Float sinograms */
    blank = phist_data->blank;          /* Float blank sinogram */
    attn = phist_data->attn;            /* Float attenuation correction */
    
    /* Setup "known" header values */
    if (_remap) {
      /* Number of X dimension elements - projections */
      pmain_hdr->x_dim = _remap_projs;                
      /* Number of Y dimension elements - angles */
      pmain_hdr->y_dim = _remap_angles;
    } else {
      /* Number of X dimension elements - projections */
      pmain_hdr->x_dim = nprojs;                
      /* Number of Y dimension elements - angles */
      pmain_hdr->y_dim = nangs;
    }
    /* Calculate the total number of sinograms for current binning type */
    if (_bin_type == SSRB) {     
      /* Number of dimensions */
      pmain_hdr->number_of_dimensions = 3;                 
      /* Number of Z dimension elements - "planes" */
      pmain_hdr->z_dim = _max_Z;                  
      /* Number of W dimension elements - axes */
      pmain_hdr->w_dim = _nAxes;
    } else {
      /* Get # of "axes" for 3D */     
      /* Number of dimensions */
      pmain_hdr->number_of_dimensions = 4;                 
      /* Number of Z dimension elements - "planes" */
      pmain_hdr->z_dim = _max_Z;                  
      /* Number of W dimension elements - axes */
      pmain_hdr->w_dim = _nAxes;
      /* Set number of "changing" elements - i.e. number of "axes" */
      pmain_hdr->num_delta_elements = _nAxes;
      pmain_hdr->delta_elements[0] = _max_Z;  /* Set it in header */ 
      if (_nAxes > 1) {                      /* Add in the planes/axis */
        for (i = 1; i < _nAxes; i++) {
          /* Get current number of "planes" for this axis and 
             it in header */
          pmain_hdr->delta_elements[i] = 2 * z_elems[i];
          /* Check for blank file and normalization */
          if ((_output_mode == NormData) && (_pblank_info != NULL) && 
              (_acq_mode != ACQ_COIN)) {
            _pblank_info->main_hdr.delta_elements[i] = 
                               pmain_hdr->delta_elements[i];
          } 
        }
      }
    }
    /* Check for blank file and normalization */
    if ((_output_mode == NormData) && (_pblank_info != NULL) && 
        (_acq_mode != ACQ_COIN)) {
      /* Number of X dimension elements - projections */
      _pblank_info->main_hdr.x_dim = nprojs;                
      /* Number of Y dimension elements - angles */
      _pblank_info->main_hdr.y_dim = nangs;     
      /* Number of dimensions */
      _pblank_info->main_hdr.number_of_dimensions = 
                            pmain_hdr->number_of_dimensions;                 
      /* Number of Z dimension elements - "planes" */
      _pblank_info->main_hdr.z_dim = pmain_hdr->z_dim;                  
      /* Number of W dimension elements - axes */
      _pblank_info->main_hdr.w_dim = pmain_hdr->w_dim;
      /* Set number of "changing" elements - i.e. number of "axes" */
      _pblank_info->main_hdr.num_delta_elements = 
                            pmain_hdr->num_delta_elements;
      _pblank_info->main_hdr.delta_elements[0] = 
                            pmain_hdr->delta_elements[0];
    }
    
    /* Get number of "segments" */
    nSegs = (2 * _nAxes) - 1;
    
    /* Setup size info */
    tot_sino_size = _tot_Z * sino_size;
    /* Setup offset for delays, if needed */
    switch (_delays_usage) {
      case NO_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* No offset for delay sino volume */
        local_events[0] = PROMPTS;      /* Setup "event types" */
        local_events[1] = PROMPTS;      /*   "really" not used */
        break;
      case SUBTRACT_DELAYS:
      case SUBTRACT_GENERATED_DELAYS:
        num_sinos = 1;                  /* Only "1" sino volume */
        delay_offset = 0;               /* Offset to "trues" (p-d) sino vol */
        local_events[0] = TRUES;        /* Setup "event types" */
        local_events[1] = TRUES;      /*   "really" not used */
        break;
      case SEPARATE_DELAYS:
      case SEPARATE_GENERATED_DELAYS:
      default:
        num_sinos = 2;                  /* "2" sino volumes */
        delay_offset = tot_sino_size;   /* Offset to delays sino volume */
        local_events[0] = PROMPTS;      /* Setup "event types" */
        local_events[1] = DELAYS;
        break;
    }
    /* Always do prompts and delays separate, regardless of "delays_usage" */
    if ((_output_mode != NormData) && !_limited_memory) {
      num_sinos = 2;                    /* "2" sino volumes */
      delay_offset = tot_sino_size;     /* Offset to delays sino volume */
    }
    /* Check to see if it's "singles" */
    if (_acq_mode == ACQ_SINGLES) {
      local_events[0] = SINGLES;        /* Setup "event types" */
      local_events[1] = SINGLES;        /*   "really" not used */
      /* If singles, ONLY "prompts" are needed */
      num_sinos = 1;                  /* Only "1" sino volume */
      delay_offset = 0;               /* No offset for delay sino volume */
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //tot_sinos = _gating_bins * num_sinos;     /* Get "total" sinos in ALL gates */
    tot_sinos = num_sinos;     /* Get "total" sinos in SINGLE gates */
    
    /* Count for crystal interference arrays */
    study_inter_cnt = nprojs * _trans_crys_per_blk;
    
    /* Calculate count for transaxial pointer offset arrays */
    itmp = 2;
    crys_shft = 1;
    while (itmp < _crys_per_ring)  {
      itmp *= 2;      /* Get pwr of 2 crystal number */
      crys_shft++;     /*   and get number of shifts */
    }
    crys_pwr2 = itmp;                        /* Save the "offset" */
    crys_pwr2_sq = crys_pwr2 * crys_pwr2;    /* Get the square */
    
    /* Calculate count for axial pointer offset arrays */
    itmp = 2;
    axial_shft = 1;
    /* while (itmp < (_axial_crys * _axial_crys)) { */
    while (itmp < _axial_crys) { 
      itmp *= 2;         /* Get pwr of 2 crystal number */
      axial_shft++;       /*   and get the "shift" */
    }
    axial_pwr2 = itmp;                   /* Save the "offset" */
    axial_pwr2_sq = axial_pwr2 * axial_pwr2;     /* Get the square */
    axial_crys_sq = _axial_crys * _axial_crys;
    
    /* "Clear" the decay and gating factors */
    decay_factor = 1.0F;
    gating_factor = 1.0F;
    direct_corr = 1.0F;         /* "Direct" axis correction for different span/ring differences */
    
    /* Initialize component normalization data structure */
    Errflg = init_comp_norm_data(&comp_norm_data);
    if (Errflg) {
      sprintf(ErrBuf, " Error initializing component normalization data structure.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    
    /* Create component normalization data arrays */
    Errflg = create_comp_norm_data(&comp_norm_data);
    if (Errflg) {
      sprintf(ErrBuf, " Error creating component normalization data structure.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that DID get created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE);
    }
    
    /* Setup pointers to each of the component normalization data arrays */
      /* Axial ring histogram */
    axial_avg = comp_norm_data.axial_avg;
      /* Normalized axial ring histogram */
    faxial_avg = comp_norm_data.faxial_avg;
      /* Axial prompt histogram */
    axial_prompt = comp_norm_data.axial_prompt;
      /* Axial delay histogram */
    axial_delay = comp_norm_data.axial_delay;
      /* Axial delay/prompt ratio */
    axial_delay_prompt = comp_norm_data.axial_delay_prompt;
      /* Axial geometric prompt histogram */
    axial_geo_prompt = comp_norm_data.axial_geo_prompt;
      /* Axial geometric delay histogram */
    axial_geo_delay = comp_norm_data.axial_geo_delay;
      /* Axial geometric delay/prompt ratio */
    axial_geo_delay_prompt = comp_norm_data.axial_geo_delay_prompt;
      /* Normalized transaxial angle average */
    angle_avg = comp_norm_data.angle_avg;
      /* Transaxial prompt histogram */
    crys_inter_prompt = comp_norm_data.crys_inter_prompt;
      /* Transaxial delay histogram */
    crys_inter_delay = comp_norm_data.crys_inter_delay;
      /* Transaxial delay/prompt ratio */
    crys_inter_delay_prompt = comp_norm_data.crys_inter_delay_prompt;
      /* "float" crystal efficiency histogram */
    fcrys_hist = comp_norm_data.fcrys_hist;
      /* "float" axial crystal efficiency histogram */
    axial_crys_hist = comp_norm_data.axial_crys_hist;
      /* "float" transaxial crystal efficiency histogram */
    transaxial_crys_hist = comp_norm_data.transaxial_crys_hist;
      /* "float" block crystal efficiency histogram */
    blk_crys_hist = comp_norm_data.blk_crys_hist;
      /* "float" axial block crystal efficiency histogram */
    axial_blk_crys_hist = comp_norm_data.axial_blk_crys_hist;
      /* "float" transaxial block crystal efficiency histogram */
    transaxial_blk_crys_hist = comp_norm_data.transaxial_blk_crys_hist;
      /* "Average" sinogram */
    avg_sino = comp_norm_data.avg_sino;
    
    /* Clear axial ring histograms */
    for (i = 0; i < axial_crys_sq; i++) {
      axial_avg[i] = 0L;
      faxial_avg[i] = 0.0F;
      
      axial_prompt[i] = 0.0F;
      axial_delay[i] = 0.0F;
      axial_delay_prompt[i] = 0.0F;
      
      axial_geo_prompt[i] = 0L;
      axial_geo_delay[i] = 0L;
      axial_geo_delay_prompt[i] = 0.0F;
    }
    /* Clear transaxial angle average */
    for (i = 0; i < _tot_Z; i++) {
      angle_avg[i] = 0.0F;
    }
    /* Clear transaxial prompt/delay histograms and ratio and crystal interference array */
    for (i = 0; i < study_inter_cnt; i++) {
      crys_inter_prompt[i] = 0.0F;
      crys_inter_delay[i] = 0.0F;
      crys_inter_delay_prompt[i] = 0.0F;
      crys_inter[i] = 0.0F;
    }
    /* Clear "float" crystal efficiency histograms */
    fzero(fcrys_hist, tot_crys);
    fzero(axial_crys_hist, _axial_crys);
    fzero(transaxial_crys_hist, _crys_per_ring);
    /* Clear "float" block crystal efficiency histogram */
    itmp = _axial_crys_per_blk * _trans_crys_per_blk;
    for (i = 0; i < itmp; i++) {
      blk_crys_hist[i] = 0.0F;
    }
    /* Clear "float" axial/transaxial block crystal efficiency histograms */
    for (i = 0; i < _axial_crys_per_blk; i++) {
      axial_blk_crys_hist[i] = 0.0F;
    }
    for (i = 0; i < _trans_crys_per_blk; i++) {
      transaxial_blk_crys_hist[i] = 0.0F;
    }
    
    /* Get pointer to starting sino */
    cur_sino = sino;
    delay_sino = &sino[delay_offset];
         
    /* Clear crystal efficiencies for histogramming */
    eff_tot = 0;
    fzero(fcrys_hist, tot_crys);
    izero(crys_hist, tot_crys);
    
    /* Check for generating norm from debug component norm */
    if (_debug & DEBUG_INPUT_COMP_NORM) {
      /* Read in crystal efficiencies */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_crystal_efficiencies.eff");
      /* Open the file by just doing a read with "rb" */
      fptr = fopen(str0, "rb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening crystal efficiency file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Reading crystal efficiency data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _axial_crys; i++) {
        /* Read each ring */
        rtn_cnt = fread(&crys_hist[i * _crys_per_ring], sizeof(int), 
                         _crys_per_ring, fptr);
        if (rtn_cnt <= 0) {
          sprintf(ErrBuf, "Error reading crystal efficiency file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          fclose(fptr);
          return(FAILURE);
        }
      }
      fclose(fptr);
      /* Get average crystal efficiency and "normalize" */
      ltmp = 0L;
      for (i = 0; i < tot_crys; i++) {
        ltmp += crys_hist[i];
      }
      rtmp = (float) ltmp / (float) tot_crys;
      if (rtmp <= 0.0F) rtmp = 1.0F;
      for (i = 0; i < tot_crys; i++) {
        fcrys_hist[i] = ((float) crys_hist[i] / rtmp);
      }
      
      /* Read in crystal axial geometric file */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_crystal_axial_geometric.dat");
      /* Open the file by just doing a read with "rb" */
      fptr = fopen(str0, "rb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening crystal axial geometric file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Reading crystal axial geometric data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      rtn_cnt = fread((char *) faxial_avg, sizeof(float), 
                       _tot_Z, fptr);
      if (rtn_cnt <= 0) {
        sprintf(ErrBuf, "Error reading crystal axial geometric file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
      
      /* Read in geometric correction file */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_geometric.dat");
      /* Open the file by just doing a read with "rb" */
      fptr = fopen(str0, "rb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE);
      }
      fprintf(stdout, "Reading geometric profile data - %s.\n", str0);
      rtn_cnt = fread((char *) crys_avg, sizeof(float), 
                       nprojs, fptr);
      if (rtn_cnt <= 0) {
        sprintf(ErrBuf, "Error reading geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
      
      /* Read in crystal interference pattern */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_crystal_interference.dat");
      /* Open the file by just doing a read with "rb" */
      fptr = fopen(str0, "rb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Reading crystal interference data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      rtn_cnt = fread((char *) crys_inter, sizeof(float), 
                       study_inter_cnt, fptr);
      if (rtn_cnt <= 0) {
        sprintf(ErrBuf, "Error reading crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
        
    } else {
      /* Check for using default geometric components */
      if (_debug & DEBUG_USE_DEF_GEO) {
        /* Get the default geometric profile for this model */
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = _pComp_Norm->geometric[i];
        }
        /* Get the default crystal interference patterns for this model */
        for (i = 0; i < study_inter_cnt; i++) {
          crys_inter[i] = _pComp_Norm->crystal_interference[i];
        }
      } else {
        /* For a cylinder, ALWAYS read in the transaxial crystal interference and geometric corrections */
      
        /* Read in geometric correction file */
        /* Setup drive and directory */
        /*
        if (_local) strcpy(str0, _ldrive);
        else strcpy(str0, _rdrive);
        strcat(str0, _test_dir);
        strcat(str0, "debug_geo.dat");
        */
        if (_local) {
          /* Use the "local" output ones */
          strcpy(str0, _base_output_filename);
        } else {
          /* Use the default set */
          strcpy(str0, _base_norm_dir);
          strcat(str0, _pModel->model_name);
        }
        strcat(str0, "_geometric.dat");
        
        /* Open the file by just doing a read with "rb" */
        fptr = fopen(str0, "rb");     /* Open the file */
        if (fptr == NULL) {                   /* No file, use the default geometric profile */
          sprintf(ErrBuf, "Geometric profile file not found - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          sprintf(ErrBuf, "  Continuing using internal default geometric profile for model %s.", 
                          _pModel->model_name);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Get the default geometric profile for this model */
          for (i = 0; i < nprojs; i++) {
            crys_avg[i] = _pComp_Norm->geometric[i];
          }
        } else {
          sprintf(ErrBuf, "Reading geometric profile data - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fread((char *) crys_avg, sizeof(float), 
                           nprojs, fptr);
          if (rtn_cnt <= 0) {
            sprintf(ErrBuf, "Error reading geometric profile file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            fclose(fptr);
            return(FAILURE);
          }
          fclose(fptr);
        }
    
        /* "Parallax" correction */
        //sprintf(ErrBuf, "Calculating parallax correction.");
        //if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        //fprintf(stdout, "%s\n", ErrBuf);
          Setup_Model_Radial_Correction(_pModel, nprojs, pmain_hdr->lld, pmain_hdr->uld, 
                                        pl_src, FALSE, FALSE);
      
        /* Read in crystal interference pattern */
        /* Setup drive and directory */
        /*
        if (_local) strcpy(str0, _ldrive);
        else strcpy(str0, _rdrive);
        strcat(str0, _test_dir);
        strcat(str0, "debug_crys_inter.dat");
        */
        if (_local) {
          /* Use the "local" output ones */
          strcpy(str0, _base_output_filename);
        } else {
          /* Use the default set */
          strcpy(str0, _base_norm_dir);
          strcat(str0, _pModel->model_name);
        }
        strcat(str0, "_crystal_interference.dat");
        /* Open the file by just doing a read with "rb" */
        fptr = fopen(str0, "rb");     /* Open the file */
        if (fptr == NULL) {                   /* A "real" problem now */
          sprintf(ErrBuf, "Crystal interference file not found - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          sprintf(ErrBuf, "  Continuing using internal default crystal interference for model %s.", 
                          _pModel->model_name);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Get the default crystal interference patterns for this model */
          for (i = 0; i < study_inter_cnt; i++) {
            crys_inter[i] = _pComp_Norm->crystal_interference[i];
          }
        } else {
          sprintf(ErrBuf, "Reading crystal interference data - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fread((char *) crys_inter, sizeof(float), 
                           study_inter_cnt, fptr);
          if (rtn_cnt <= 0) {
            sprintf(ErrBuf, "Error reading crystal interference file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            fclose(fptr);
            return(FAILURE);
          }
          fclose(fptr);
        }
        
      }
    
      /* "Plane" source correction, ONLY used for "geometric" corrections */
      if (FALSE) {
        fzero(pl_src, nprojs);
        sprintf(ErrBuf, "Calculating plane source correction.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        for (i = 0; i < nprojs; i++) {
          itmp = i - nprojs_d2;
          if (itmp < 0) itmp *= -1;
          rtmp = _radius * _radius;
          rtmp = rtmp / (_ptsrc_radius * _ptsrc_radius);
          rtmp *= (((float) sin(_PI * (float) itmp / (float) _crys_per_ring)) * 
                   ((float) sin(_PI * (float) itmp / (float) _crys_per_ring)));
          if (rtmp < 1.0) {
            rtmp = (float) sqrt(1.0F - rtmp); 
          } else {
            rtmp = 0.0F; 
          }
          pl_src[i] = rtmp;
        }
    
        /* Check for debug output */
        if (_debug & DEBUG_ROTATING_CORR) {
          /* Setup drive and directory */
          if (_local) {
              strcpy(str0, _ldrive);
              strcat(str0, _test_dir);
              strcat(str0, "pl_src.corr");
          } else {
              strcpy(str0, _base_output_filename);
              strcat(str0, "_pl_src.corr");
          }
          /* Open the file by just doing a write with "w+b" */
          fptr = fopen(str0, "wb");     /* Open the file */
          if (fptr == NULL) {                   /* A "real" problem now */
            sprintf(ErrBuf, "Error opening plane source correction file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
          sprintf(ErrBuf, "Writing plane source correction data - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        
          rtn_cnt = fwrite((char *) pl_src, sizeof(float), nprojs, fptr);
          if (rtn_cnt != nprojs) {                   /* A "real" problem now */ 
            sprintf(ErrBuf, "Error writing plane source correction file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf); 
            fprintf(stderr, "%s\n", ErrBuf);
            fclose(fptr);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE); 
          }
          fclose(fptr);
        }
      }     /* End of disabling "plane source correction"
    
    
      /* Quick and dirty..., but works... */
      if (_norm_sino_in || _norm_list_done) {      /* Sinogram data */
        /* Check for internal listmode histogramming */
        if (_norm_list_done) {          /* Sinogram histogrammed internally */
          /* Set the input scale factor ("1.0") */
          frscale = 1.0F;
          /* Convert "int" sinogram to "float" sinogram */
          for (i = 0; i < _tot_Z; i++) {
            /* Get pointer to current sinograms */
            tmp_ptr = &sino[i * sino_size];
            ftmp_ptr = &fsino[i * sino_size];
            /* Do the plane source correction on ALL planes as they're converted */
            for (j = 0; j < nangs; j ++) {
              for (k = 0; k < nprojs; k++) {
                  /* For a "norm", delays HAVE been subtracted already */
                  *ftmp_ptr = (float) *tmp_ptr;
                  tmp_ptr++;
                  ftmp_ptr++;
              }
            }
          }
        } else {                        /* It's a blank sinogram input data set */
          /* Get the input scale factor */
          frscale = _plist_info->sub_hdr.scale_factor;
          /* Assume that we're doing ONLY a frame at a time. */
          /*   So, read a frame's worth of data from the input blank sinogram */
          for (i = 0; i < _tot_Z; i++) {
            /* Get pointer to current sinogram */
            ftmp_ptr = &fsino[i * sino_size];
            /* First read the current blank sinogram -- do the "float" */
            rtn_cnt = Data_Read(_plist_info, (char *) ftmp_ptr, 
                                PROC_FLOAT, sino_size);
            if (rtn_cnt != sino_size) {     /* Check for errors */
              ErrStr = Data_Error(_plist_info);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
              fprintf(stderr, "%s\n", ErrStr);
              /* Free any arrays that have been created */
              free_comp_norm_data(&comp_norm_data);
              return(FAILURE);
            }
            /* Check for a "norm" as an input */
            if (_plist_info->main_hdr.file_type == NormData) {
              /* "Invert" the norm to make a blank, no need for correcting to a "plane source" */
              for (j = 0; j < sino_size; j++) {
                rtmp = *ftmp_ptr;
                if (rtmp != 0.0F) {
                  rtmp = (1.0F / rtmp);
                } else {
                  rtmp = 1.0F;
                }
                *ftmp_ptr = rtmp;
                ftmp_ptr++;
              }
            }
            /* For a cylinder, no need to do the plane source correction */
          }
        
          /* Set singles */
          for (i = 0; i < _tot_blks; i++) { 
            singles_samples[i] = 1;
            singles[i] = pin_sub_hdr->singles[i];
            raw_singles[i] = pin_sub_hdr->raw_singles[i];
            if (i == 0) {
              fprintf(stdout, "Singles at blk 0: %f  %f.\n", singles[i], raw_singles[i]);
            }
          }
          _singles_present = TRUE;
        }
        
        /* Clear "average" sinogram */
        fzero(avg_sino, sino_size);
        /* Find the region of the sinograms that are "valid" */
        for (i = 0; i < _max_Z; i++) {
          ftmp_ptr = &fsino[i * sino_size];
          for (j = 0; j < sino_size; j++) {
            avg_sino[j] += ftmp_ptr[j];
          }
        }
        /* Find the "edges" of the cylinder */
        for (i = 0; i < nangs; i++) {
          itmp = i * nprojs;
          /* Apply transaxial corrections */
          cur_view = (i % _trans_crys_per_blk) * nprojs;
          for (j = 0; j < nprojs; j++) {
            if (_debug & DEBUG_PRE_NORM) {
              rtmp = 1.0F;  
            } else {
              rtmp = crys_avg[j] * crys_inter[cur_view + j];
            }
            if (rtmp <= 0.0F) {
              avg_sino[itmp + j] = (avg_sino[itmp + j] / rtmp);
            } else avg_sino[itmp + j] = 1.0F;
          }
          /* Do a quick smooth on the average sinogram and find max and "edges" */
          convolve(&avg_sino[itmp], &avg_sino[itmp], nprojs, Gauss, -1);
          /* Find the max at this angle */
          smax = NLARGEF;
          for (j = 0; j < nprojs; j++) {
            if (avg_sino[itmp + j] > smax) smax = avg_sino[itmp + j];
          }
          /* Assume "edges" are 20% of max */
          smax *= 0.20F;
          k = -1;
          l = -1;
          for (j = 0; j < nprojs; j++) {
            if ((avg_sino[itmp + j] >= smax) && (k == -1)) k = j;
            if ((avg_sino[itmp + nprojs - j - 1] >= smax) && (l == -1)) l = nprojs - j - 1;
          }
          /* Setup "valid" region */
          for (j = 0; j < nprojs; j++) {
            if ((j >= k) && (j <= l)) {
              smin = ((float) k + (float) l) + 2.0F;    /* Find the "width" */
              savg = smin / 2.0F;                       /* Find the "center" */
              /* Get current length "through" cylinder*/
              rtmp = ((float) j - savg) * (_trans_pitch / 2.0F);    /* Current "x" */
              rtmp = (2.0F * (float) sqrt((smin * smin) - 
                                (rtmp * rtmp))) / 10.0F;
              rtmp = (float) exp(DEF_MU * rtmp);        /* Get attn corr value */
              avg_sino[itmp + j] = rtmp;
            }
            else avg_sino[itmp + j] = 0.0F;
          }
        }
        
        /* Compute transaxial angle average for each plane */
        //sprintf(ErrBuf, " Calculating transaxial angle average component.");
        //if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        //fprintf(stdout, "%s\n", ErrBuf);
        
        /* Clear transaxial angle average */
        fzero(angle_avg, _tot_Z);
        
        /* Compute transaxial angle correction for each plane */
        for (i = 0; i < _tot_Z; i++) {
          /* Get pointer to transaxial angle average for plane */
          itmp = i * nangs;
          /* Clear plane average */
          savg = 0.0F;
          /* Get pointer to sinogram */
          ftmp_ptr = &fsino[i * sino_size];
          /* Find average total for each projection angle */
          for (j = 0; j < nangs; j++) {
            /* Get current "crystal" position in array */
            cur_view = (j % _trans_crys_per_blk) * nprojs;
            angle_avg[itmp + j] = 0.0F;
            /* Get angular total */
            for (k = 0; k < nprojs; k++) {
              rtmp = crys_inter[cur_view + k] * crys_avg[k];
              if (rtmp != 0.0F) rtmp = (1.0F / rtmp);
              else rtmp = 0.0F;
              angle_avg[itmp + j] += (*ftmp_ptr * rtmp);
              ftmp_ptr++;
            }
            /* Add projection angle total to plane's */
            savg += angle_avg[itmp + j];
          }
          /* Take average */
          savg = (savg / (float) nangs);
          /* Normalize transaxial angle average */
          for (j = 0; j < nangs; j++) {
            if ((savg > 0.0F) && (angle_avg[itmp + j] > 0.0F)) angle_avg[itmp + j] = (angle_avg[itmp + j] / savg);
            else angle_avg[itmp + j] = 0.0F;
            angle_avg[itmp + j] = 1.0F;
          }
        }
        
        /* Compute actual axial component on each axis */
        sprintf(ErrBuf, " Calculating axial crystal components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        
        /* Clear axial component */
        fzero(faxial_avg, axial_crys_sq);
        /* Clear "axis" average */
        savg = 0.0F;
        for (j = 0; j < _nAxes; j++) {
          /* Clear "axis" count */
          scnts = 0.0F;
          /* Get offset into arrays */
          itmpA = del_z[j];
          for (k = 0; k < z_elems[j]; k++) {
            /* Set pointers to sinos */
            itmp = (itmpA + k) * sino_size;
            ftmp_ptr = &fsino[itmp];
            angle_ptr = &angle_avg[(itmpA + k) * nangs];
            /* Clear counts */
            scnts_tmp = 0.0F;
            for (l = 0; l < nangs; l++) {
              /* Get current "crystal" position in array */
              cur_view = (l % _trans_crys_per_blk) * nprojs;
              itmp = l * nprojs;
              for (ii = 0; ii < nprojs; ii++) {
                if (_debug & DEBUG_PRE_NORM) {
                  rtmp = 1.0F;  
                } else {
                  rtmp = crys_inter[cur_view + ii] * crys_avg[ii] * angle_ptr[l];
                  //if (rtmp != 0.0F) rtmp = ((1.0F / rtmp) * avg_sino[itmp + ii]);
                  //if (rtmp != 0.0F) rtmp = (1.0F / rtmp);
                  if (rtmp != 0.0F) rtmp = ((1.0F / rtmp) * avg_sino[itmp + ii]);
                  else rtmp = 0.0F;
                }
                scnts_tmp += (*ftmp_ptr * rtmp);
                ftmp_ptr++;
              }
            }
            /* Get average per plane and save it */
            scnts_tmp = (scnts_tmp / (float) sino_size);
            faxial_avg[itmpA + k] = scnts_tmp;
            /* Add it to "axis" count */
            scnts += scnts_tmp;
          }
          /* Get average per "axis", add it "total" and "normalize" axis to average */
          scnts = (scnts / (float) z_elems[j]);
          savg += scnts;
          if (scnts != 0.0F) scnts = (1.0F / scnts);
          else scnts = 0.0F;
          for (k = 0; k < z_elems[j]; k++) {
            rtmp = faxial_avg[itmpA + k];
            rtmp *= scnts;
            /* "Fix" axial correction */
            if (rtmp != 0.0F) faxial_avg[itmpA + k] = rtmp;
            else faxial_avg[itmpA + k] = 0.0F;
          }
          /* Save current axis "count" */
          axial_prompt[itmpA] = scnts;
          /* Check for "negative" axis */
          if (j != 0) {
            /* Clear "axis" count */
            scnts = 0.0F;
            itmpA = del_z[j] + z_elems[j];
            for (k = 0; k < z_elems[j]; k++) {
              /* Set pointers to sinos */
              itmp = (itmpA + k) * sino_size;
              ftmp_ptr = &fsino[itmp];
              angle_ptr = &angle_avg[(itmpA + k) * nangs];
              /* Clear counts */
              scnts_tmp = 0.0F;
              for (l = 0; l < nangs; l++) {
                /* Get current "crystal" position in array */
                cur_view = (l % _trans_crys_per_blk) * nprojs;
                itmp = l * nprojs;
                for (ii = 0; ii < nprojs; ii++) {
                  rtmp = crys_inter[cur_view + ii] * crys_avg[ii] * angle_ptr[l];
                  //if (rtmp != 0.0F) rtmp = ((1.0F / rtmp) * avg_sino[itmp + ii]);
                  //if (rtmp != 0.0F) rtmp = (1.0F / rtmp);
                  if (rtmp != 0.0F) rtmp = ((1.0F / rtmp) * avg_sino[itmp + ii]);
                  else rtmp = 0.0F;
                  scnts_tmp += (*ftmp_ptr * rtmp);
                  ftmp_ptr++;
                }
              }
              /* Get average per plane and save it */
              scnts_tmp = (scnts_tmp / (float) sino_size);
              faxial_avg[itmpA + k] = scnts_tmp;
              /* Add it to "axis" count */
              scnts += scnts_tmp;
            }
            /* Get average per "axis", add it "total" and "normalize" axis to average */
            scnts = (scnts / (float) z_elems[j]);
            savg += scnts;
            if (scnts != 0.0F) scnts = (1.0F / scnts);
            else scnts = 0.0F;
            for (k = 0; k < z_elems[j]; k++) {
              rtmp = faxial_avg[itmpA + k];
              rtmp *= scnts;
              /* "Fix" axial correction */
              if (rtmp != 0.0F) faxial_avg[itmpA + k] = rtmp;
              else faxial_avg[itmpA + k] = 0.0F;
            }
            /* Save current axis "count" */
            axial_prompt[itmpA] = scnts;
          }
        }
        /* Don't average across axes */
        //if (FALSE) {
          /* Get average across axes */
          savg = (savg / (float) ((2 * (_nAxes - 1)) + 1));
          /* "Normalize" across axes */
          for (j = 0; j < _nAxes; j++) {
            itmp = del_z[j];
            rtmp = axial_prompt[itmp] * savg;
            if (j == 0) direct_corr = rtmp;
            for (k = 0; k < z_elems[j]; k++) {
              if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
              else faxial_avg[itmp + k] = 0.0F;
            }
            /* Check for "negative" axis */
            if (j != 0) {
              itmp = del_z[j] + z_elems[j];
              rtmp = axial_prompt[itmp] * savg;
              for (k = 0; k < z_elems[j]; k++) {
                if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
                else faxial_avg[itmp + k] = 0.0F;
              }
            }
          }
        //} /* End of "don't average across axes */
        /* Invert "direct" axis correction */
        if (direct_corr > 0.0F) direct_corr = (1.0F / direct_corr);
        else direct_corr = 1.0F;
        
        /* Using the corrections, find the crystal efficiencies ONLY within the cylinder */
        sprintf(ErrBuf, " Calculating crystal efficiencies.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        
        /* Clear efficiencies */
        fzero(fcrys_hist, tot_crys);
        izero(crys_hist, tot_crys);
        for (ay = 0; ay < _axial_crys; ay++) {
          ///* Use ONLY the "directs" for now */
          //by = ay;
         /* Use ALL, except for beyond ring difference */
         for (by = ay; by < _axial_crys; by++) {
         /* Do a "quick" check on the ring difference && (_span <= 3) */
         itmp = ay - by;
         if (((_debug & DEBUG_DIRECT_EFF) && (itmp == 0)) || 
             (!(_debug & DEBUG_DIRECT_EFF) && ((itmp <= _max_rd) && (-itmp <= _max_rd)))) {
         //if ((itmp <= _max_rd) && (-itmp <= _max_rd)) {
         //if (itmp == 0) {
          for (ax = 0; ax < _crys_per_ring; ax++) {
            /* "Direct" axis needs to process ONLY a "single" set of transaxial LORs */
            if (ay == by) bx_start = ax;
            else bx_start = 0;
            for (bx = bx_start; bx < _crys_per_ring; bx++) {
              /* Do ONLY for "different" transaxial crystals */
              if (ax != bx) {
                r_theta = -1L;
                /* Get offsets */
                Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                         &calc_proj, &calc_theta, &calc_ring_diff);
                /* Sinogram position */
                itmp = calc_proj + nprojs_d2;
                if ((itmp >= 0) && (itmp < nprojs)) {
                  if ((calc_theta >= 0) && (calc_theta < nangs)) {
                    itmp += (calc_theta * nprojs);
                    r_theta = (int) itmp;
                  }
                }
                
                /* Use ONLY the projections within the cylinder for efficiencies */
                if (r_theta != -1) {
                  /* Get axial offset */
                  Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                  /* Get offset into axial plane histogram */
                  if ((ay - by) == calc_ring_diff) {
                    itmp = (ay << axial_shft) + by;
                    axial_offset = (ay * _axial_crys) + by;
                  } else {
                    itmp = (by << axial_shft) + ay;
                    axial_offset = (by * _axial_crys) + ay;
                  }
                  sino_ptr = sino_offset[itmp];         /* Get axial offset */
                  /* Get current "crystal" position in array */
                  //itmp = calc_proj + nprojs_d2;
                  /* Check for "valid" region in the sinogram */
                  //if (avg_sino[r_theta + itmp] <= 0.0F) sino_ptr = -1;
                  if (sino_ptr != -1) {
                    /* Get correction factor */
                    if (_debug & DEBUG_PRE_NORM) {
                      rtmp = 1.0F;  
                    } else { 
                      rtmp = faxial_avg[sino_ptr];
                    }
                    rtmp *= angle_avg[(sino_ptr * nangs) + calc_theta];
                    sino_ptr *= sino_size;
                    if ((sino_ptr >= 0) && (sino_ptr < tot_sino_size)) {
                      /* Get current "crystal" position in array */
                      itmp = calc_proj + nprojs_d2;
                      cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                      /* Get correction factor */
                      if (_debug & DEBUG_PRE_NORM) {
                        rtmp *= 1.0F;  
                      } else {
                        rtmp *= crys_avg[itmp] * crys_inter[cur_view + itmp];
                      }
                      /* Check for "full" crystal efficiency output */
                      if (_debug & DEBUG_FULL_CRYS_EFF) {
                        rtmp = 1.0F;
                      }
                      if (rtmp > 0.0F) rtmp = (fsino[sino_ptr + r_theta] / rtmp) * avg_sino[r_theta + itmp];
                      else rtmp = 0.0F;
                      /* Get efficiencies */
                      fcrys_hist[(ay * _crys_per_ring) + ax] += rtmp; 
                      fcrys_hist[(by * _crys_per_ring) + bx] += rtmp;
                      /* Get count of bins "used" */
                      //if (rtmp > 0.0F) {
                        crys_hist[(ay * _crys_per_ring) + ax]++; 
                        crys_hist[(by * _crys_per_ring) + bx]++;
                      //}
                    }
                  }
                }
              }
            }
          }
         }
         }
        }
        
      } else {  /* Listmode data */
        /* Make sure listmode file is at beginning */
        ErrStr = Reset_List_Mode(_plist_info);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE);
        }
        /* Set listmode buffer reset */
        _listbuf_reset = TRUE;
    
        /* Process list mode data into an "average" sinogram and "average" Michelogram */
    
        /* Get time for "next" histogramming */
        time(&t1);
    
        _tot_coins = 0L;
        local_coins = 0L;
        next_coins = 1000000L;
        eff_tot = 0;            /* Clear "bad" counts */
        sprintf(ErrBuf, "Starting histogramming.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
    
        sprintf(ErrBuf, " Calculating axial crystal components.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        /* Get average axial plane efficiency */
        /*
        rtmp = 0.0F;
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            rtmp += faxial_avg[itmp];
          }
        }
        rtmp = (rtmp / (float) (_axial_crys * _axial_crys));
        for (i = 0; i < _axial_crys; i++) {
          for (j = 0; j < _axial_crys; j++) {
            //itmp = (i << axial_shft) + j;
            itmp = (i * _axial_crys) + j;
            faxial_avg[itmp] = (faxial_avg[itmp] / rtmp);
            if (faxial_avg[itmp] <= MIN_NORM) faxial_avg[itmp] = 1.0F;
          }
        }
        */
        /* Get average axial plane efficiency PER axis */
        savg = 0.0F;
        for (i = 0; i < _nAxes; i++) {
          rtmp = 0.0F;
          ftmp_ptr = &faxial_avg[del_z[i]];
          for (j = 0; j < z_elems[i]; j++) {
            rtmp += ftmp_ptr[j];
          }
          if (rtmp != 0.0F) rtmp = ((float) z_elems[i] / rtmp);
          else rtmp = 1.0F;
          scnts = 0.0F;
          for (j = 0; j < z_elems[i]; j++) {
            ftmp_ptr[j] *= rtmp;
            if (ftmp_ptr[j] <= MIN_NORM) ftmp_ptr[j] = 1.0F;
            scnts += ftmp_ptr[j];
          }
          savg += (scnts / (float) z_elems[i]);
          if (i != 0) {
            rtmp = 0.0F;
            ftmp_ptr = &faxial_avg[del_z[i] + z_elems[i]];
            for (j = 0; j < z_elems[i]; j++) {
              rtmp += ftmp_ptr[j];
            }
            if (rtmp != 0.0F) rtmp = ((float) z_elems[i] / rtmp);
            else rtmp = 1.0F;
            scnts = 0.0F;
            for (j = 0; j < z_elems[i]; j++) {
              ftmp_ptr[j] *= rtmp;
              if (ftmp_ptr[j] <= MIN_NORM) ftmp_ptr[j] = 1.0F;
              scnts += ftmp_ptr[j];
            }
            savg += (scnts / (float) z_elems[i]);
          }
        }
        itmp = (2 * (_nAxes - 1)) + 1;
        if (savg != 0.0F) savg = ((float) itmp / savg);
        else savg = 1.0F;
        ftmp_ptr = faxial_avg;
        for (i = 0; i < _tot_Z; i++) {
          *ftmp_ptr *= savg;
          if (*ftmp_ptr <= MIN_NORM) *ftmp_ptr = 1.0F;
          ftmp_ptr++;
        }
    
        /* End of "iterative" loop */
    
        //if (_debug & DEBUG_ROTATING_CORR) {
        /* Continue through the listmode data and get the "corrected" crystal efficiencies */
    
        /* Get time for "next" histogramming */
        time(&t1);
        local_coins = 0L;
        next_coins = 1000000L;
        /* Clear crystal efficiencies */
        for (i = 0; i < tot_crys; i++) {
          crys_hist[i] = 0L;
          fcrys_hist[i] = 0.0F;
        }
    
        sprintf(ErrBuf, "Continue processing listmode data file for crystal efficiencies.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        //while ((!get_event(_plist_info, phist_data)) && (_tevent_counter < 10000000L)) {
        while (!get_event(_plist_info, phist_data)) {
          if (_hist_on) {
            skip_hist = DO_HIST;            /* Normally DO NOT skip histogramming */
            /* Get prompt or delay */
            prompt = _current_event;
        
            /* Get A detector from event */
            ax = _ax_crys;
            ay = _ay_crys;
        
            /* Get B detector from event */
            bx = _bx_crys;
            by = _by_crys;
        
            /* Do a "quick" check on the ring difference */
            itmp = ay - by;
            if ((itmp > _max_rd) || (-itmp > _max_rd)) skip_hist = SKIP_HIST;
            /* ONLY do the "DIRECTS" */
            if (itmp != 0) skip_hist = SKIP_HIST;
        
            /* Skip histogramming if set */
            if (skip_hist != SKIP_HIST) {
              r_theta = -1L;
              /* Get offsets */
              Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                       &calc_proj, &calc_theta, &calc_ring_diff);
              /* Sinogram position */
              itmp = calc_proj + nprojs_d2;
              if ((itmp >= 0) && (itmp < nprojs)) {
                if ((calc_theta >= 0) && (calc_theta < nangs)) {
                  itmp += (calc_theta * nprojs);
                  r_theta = (int) itmp;
                }
              }
        
              if (r_theta >= sino_size) {
                sprintf(ErrBuf, "\nExceeded sino_size: %d.", r_theta);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              } else if (r_theta != -1) {
                /* Get axial offset */
                Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                /* Get offset into axial plane histogram */
                if ((ay - by) == calc_ring_diff) {
                  itmp = (ay << axial_shft) + by;
                  axial_offset = (ay * _axial_crys) + by;
                } else {
                  itmp = (by << axial_shft) + ay;
                  axial_offset = (by * _axial_crys) + ay;
                }
                sino_ptr = sino_offset[itmp];         /* Get axial offset */
                //sino_ptr = 0;                           /* ONLY a single sinogram plane */
                if (sino_ptr == -1) {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                } else if (sino_ptr >= _tot_Z) {
                  sprintf(ErrBuf, "\nExceeded _tot_Z: %d.", _tot_Z);
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                  skip_hist = SKIP_HIST;
                } else if (sino_ptr != -1) {
                  //sino_ptr *= sino_size;
                  if ((sino_ptr < 0) || (sino_ptr >= _tot_Z)) {
                    if (_log_ptr != NULL) {
                      fprintf(_log_ptr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                      (sino_ptr + r_theta), _tot_coins);
                      fprintf(_log_ptr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    }
                    fprintf(stderr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                    (sino_ptr + r_theta), _tot_coins);
                    fprintf(stderr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d.\n", 
                                      sino_ptr, r_theta,
                                      calc_plane_offset, 
                                      calc_ring_diff, _span, calc_axis);
                    skip_hist = SKIP_HIST;
                  }
                  
                  itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                  itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                
                  /* Use only if "direct" */
                  //if (ay != by) skip_hist = SKIP_HIST;
                  /* Check for "true" or "scatter" */
                  if (skip_hist == DO_HIST) {
                    /* Get correction factor */
                    itmp = calc_proj + nprojs_d2;
                    /* Get current "crystal" position in array */
                    cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                    /* Get components correction */
                    //rtmp = (axial_delay_prompt[axial_offset] * crys_inter_delay_prompt[cur_view + itmp]) / 
                    //       (crys_avg[itmp] * crys_inter[cur_view + itmp] * 
                    //        faxial_avg[sino_ptr]);
                    rtmp = (axial_delay_prompt[sino_ptr] * crys_inter_delay_prompt[cur_view + itmp]) / 
                           (crys_avg[itmp] * crys_inter[cur_view + itmp] * 
                            faxial_avg[sino_ptr]);
                    //rtmp = 1.0F / (crys_avg[itmp] * crys_inter[cur_view + itmp] * faxial_avg[sino_ptr]);
                    /* Check for prompt or delay */
                    if (prompt) {
                      /* Increment crystal efficiency histogram */
                      crys_hist[itmpA] += 1;
                      fcrys_hist[itmpA] += rtmp;
                      crys_hist[itmpB] += 1;
                      fcrys_hist[itmpB] += rtmp;
                      _prompt_counter++;    /* Increment prompts or singles */
                      _true_counter++;      /* Increment trues count */
                    } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                      /* Decrement crystal efficiency histogram */
                      crys_hist[itmpA] -= 1;
                      fcrys_hist[itmpA] -= rtmp;
                      crys_hist[itmpB] -= 1;
                      fcrys_hist[itmpB] -= rtmp;
                      _delay_counter++;     /* Increment delays count */
                      _true_counter--;      /* Decrement trues count */
                    }
                  }
                  /* Get total coincidences... */
                  _tot_coins++;
                  local_coins++;
                  if (next_coins <= local_coins) {
                    /* Get time for histogramming */
                    time(&t2);
                    del_t = difftime(t2, t1);
                    rtmp = (float) local_coins / (float) del_t;
                    fprintf(stdout, "Total events: %10I64d  at time %8.1f secs (processing %7d/sec).\r", 
                                     _tot_coins, 
                                     ((float) _elapsed_time / _time_ticks), (int) rtmp);
                    next_coins += 1000000L;
                  }
                } else {
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  } else {
                    _unhist_delay_counter++;     /* Increment delays count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                }
              } else {
                /* Check for prompt or delay */
                if (prompt) {
                  _unhist_prompt_counter++;    /* Increment prompts or singles */
                  _unhist_true_counter++;      /* Increment trues count */
                } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                  _unhist_delay_counter++;     /* Increment delays count */
                  _unhist_true_counter--;      /* Decrement trues count */
                } else {
                  _unhist_delay_counter++;     /* Increment delays count */
                }
                _skip_counter++;                  /* Increment skip counter */
              }
            } else {
              /* Check for prompt or delay */
              if (prompt) {
                _unhist_prompt_counter++;    /* Increment prompts or singles */
                _unhist_true_counter++;      /* Increment trues count */
              } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
                _unhist_delay_counter++;     /* Increment delays count */
                _unhist_true_counter--;      /* Decrement trues count */
              } else {
                _unhist_delay_counter++;     /* Increment delays count */
              }
              _skip_counter++;                    /* Increment skip counter */
            }
          } else {
            /* Check for prompt or delay */
            if (prompt) {
              _unhist_prompt_counter++;    /* Increment prompts or singles */
              _unhist_true_counter++;      /* Increment trues count */
            } else if (_delays_usage == SUBTRACT_DELAYS) {        /* The "rest" are delays */
              _unhist_delay_counter++;     /* Increment delays count */
              _unhist_true_counter--;      /* Decrement trues count */
            } else {
              _unhist_delay_counter++;     /* Increment delays count */
            }
            _skip_counter++;                    /* Increment skip counter */
          }
          if (_debug_ptr && (_debug & DEBUG_TIME) && (_tot_coins > 2048000L)) break;
        }
    
        /* Get time for histogramming */
        time(&t2);
        del_t = difftime(t2, t1);
        sprintf(ErrBuf, " Crystal efficiency histogramming time: %f secs.", del_t);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "\n%s\n", ErrBuf);
        
        //}
    
      }   /* End of "sino_in" if-then-else */
    
    } /* End of DEBUG_INPUT_COMP_NORM */
    
    /* Get the "average" efficiencies */
    /* "Clear" efficiency count unless it's a "debug" */
    //if (!(_debug & DEBUG_FULL_CRYS_EFF)) {
    //  for (i = 0; i < tot_crys; i++) {
    //    crys_hist[i] = 1L;
    //  }
    //}
    
    /* Get the axial, transaxial, and block crystal efficiencies */
    for (i = 0; i < tot_crys; i++) {
      /* Get transaxial block */
      ax = (i % _crys_per_ring) / _trans_crys_per_blk;
      /* Get axial block */
      ay = (i / _crys_per_ring) / _axial_crys_per_blk;
      /* Add counts */
      axial_crys_hist[ay] += (fcrys_hist[i] / (float) crys_hist[i]);
      transaxial_crys_hist[ax] += (fcrys_hist[i] / (float) crys_hist[i]);
      
      /* Get transaxial block crystal */
      ax = (i % _crys_per_ring) % _trans_crys_per_blk;
      /* Get axial block crystal */
      ay = (i / _crys_per_ring) % _axial_crys_per_blk;
      /* Add counts */
      blk_crys_hist[(ay * _trans_crys_per_blk) + ax] += fcrys_hist[i];
    }
    /* Get the axial crystal efficiency average and form "correction" */
    savg = 0.0F;
    for (i = 0; i < _num_axial_blks; i++) {
      savg += axial_crys_hist[i];
    }
    rtmp = savg / (float) _num_axial_blks;
    for (i = 0; i < _num_axial_blks; i++) {
      if (axial_crys_hist[i] > 0.0F) axial_crys_hist[i] = (rtmp / axial_crys_hist[i]);
      else axial_crys_hist[i] = 0.0F;
      /* Don't use correction, if not "3D" */
      //if (_span > 3) axial_crys_hist[i] = 1.0F;
    }
    /* Get the transaxial crystal efficiency average and form "correction" */
    savg = 0.0F;
    for (i = 0; i < _num_trans_blks; i++) {
      savg += transaxial_crys_hist[i];
    }
    rtmp = savg / (float) _num_trans_blks;
    for (i = 0; i < _num_trans_blks; i++) {
      if (transaxial_crys_hist[i] > 0.0F) transaxial_crys_hist[i] = (rtmp / transaxial_crys_hist[i]);
      else transaxial_crys_hist[i] = 0.0F;
      /* Don't use correction, if not "3D" */
      //if (_span > 3) transaxial_crys_hist[i] = 1.0F;
    }
    /* Get the axial/transaxial block crystal efficiency and block average */
    savg = 0.0F;
    itmp = _axial_crys_per_blk * _trans_crys_per_blk;
    for (i = 0; i < itmp; i++) {
      /* Get transaxial crystal */
      ax = i % _trans_crys_per_blk;
      /* Get axial crystal */
      ay = i / _trans_crys_per_blk;
      /* Add counts */
      axial_blk_crys_hist[ay] += blk_crys_hist[i];
      transaxial_blk_crys_hist[ax] += blk_crys_hist[i];
      savg += blk_crys_hist[i];
    }
    rtmp = savg / (float) itmp;
    if (rtmp <= 0.0F) rtmp = 1.0F;
    for (i = 0; i < itmp; i++) {
      blk_crys_hist[i] = (blk_crys_hist[i] / rtmp);
    }
    /* Get average axial/transaxial block crystal efficiency */
    savg = 0.0F;
    for (i = 0; i < _axial_crys_per_blk; i++) {
      savg += axial_blk_crys_hist[i];
    }
    rtmp = savg / (float) _axial_crys_per_blk;
    if (rtmp <= 0.0F) rtmp = 1.0F;
    for (i = 0; i < _axial_crys_per_blk; i++) {
      axial_blk_crys_hist[i] = (axial_blk_crys_hist[i] / rtmp);
    }
    savg = 0.0F;
    for (i = 0; i < _trans_crys_per_blk; i++) {
      savg += transaxial_blk_crys_hist[i];
    }
    rtmp = savg / (float) _trans_crys_per_blk;
    if (rtmp <= 0.0F) rtmp = 1.0F;
    for (i = 0; i < _trans_crys_per_blk; i++) {
      transaxial_blk_crys_hist[i] = (transaxial_blk_crys_hist[i] / rtmp);
    }
    
    /* Get average crystal efficiency and correct for axial and transaxial "errors" */
    savg = 0.0F;
    for (i = 0; i < tot_crys; i++) {
      /* Get transaxial block */
      ax = (i % _crys_per_ring) / _trans_crys_per_blk;
      /* Get axial block */
      ay = (i / _crys_per_ring) / _axial_crys_per_blk;
      fcrys_hist[i] = ((fcrys_hist[i] / (float) crys_hist[i]) * 
                       axial_crys_hist[ay] * transaxial_crys_hist[ax]);
      //fcrys_hist[i] = (fcrys_hist[i] / (float) crys_hist[i]);
      savg += fcrys_hist[i];
    }
    rtmp = savg / (float) tot_crys;
    if (rtmp <= 0.0F) rtmp = 1.0F;
    for (i = 0; i < tot_crys; i++) {
      fcrys_hist[i] = (fcrys_hist[i] / rtmp);
    }
    /* Store an "integer" version of the efficiency */
    for (i = 0; i < tot_crys; i++) {
      rtmp = EFF_OUTPUT_FACTOR * fcrys_hist[i];
      crys_hist[i] = (int) rtmp;
    }
    
    if (_eff_ptr != NULL) {
      sprintf(ErrBuf, "Writing crystal efficiency histogram.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _axial_crys; i++) {
        /* Output each ring */
        rtn_cnt = fwrite(&crys_hist[i * _crys_per_ring], sizeof(int), 
                         _crys_per_ring, _eff_ptr);
        if (rtn_cnt != _crys_per_ring) {
          sprintf(ErrBuf, "Error writing crystal efficiency histogram.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE);
        }
      }
    }
    
    /* For now do this "here" - adjust end planes to avoid BIG offsets */
    /*
    faxial_avg[0] = (2.0F * faxial_avg[2]) - faxial_avg[4];
    if (faxial_avg[0] <= 0.0F) faxial_avg[0] = 1.0F;
    faxial_avg[1] = (2.0F * faxial_avg[3]) - faxial_avg[5];
    if (faxial_avg[1] <= 0.0F) faxial_avg[1] = 1.0F;
    faxial_avg[_max_Z - 1] = (2.0F * faxial_avg[_max_Z - 3]) - faxial_avg[_max_Z - 5];
    if (faxial_avg[_max_Z - 1] <= 0.0F) faxial_avg[_max_Z - 1] = 1.0F;
    faxial_avg[_max_Z - 2] = (2.0F * faxial_avg[_max_Z - 4]) - faxial_avg[_max_Z - 6];
    if (faxial_avg[_max_Z - 2] <= 0.0F) faxial_avg[_max_Z - 2] = 1.0F;
    */
    
    /* Get time for "next" histogramming */
    time(&t1);
    
    /* Output crystal axial geometric components */
    strcpy(str0, _base_output_filename);
    strcat(str0, "_crystal_axial_geometric.dat");
    /* Open the file by just doing a write with "wb" or "ab+" */
    if (_frame_count == 0) {
      fptr = fopen(str0, "wb");     /* Open the file */
    } else {
      fptr = fopen(str0, "ab+");     /* Open the file */
    }
    if (fptr == NULL) {                   /* A "real" problem now */
      sprintf(ErrBuf, "Error opening crystal axial geometric file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE); 
    }
    sprintf(ErrBuf, "Writing crystal axial geometric data - %s.", str0);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    //rtn_cnt = fwrite((char *) faxial_avg, sizeof(float), 
    //                 axial_crys_sq, fptr);
    rtn_cnt = fwrite((char *) faxial_avg, sizeof(float), 
                     _tot_Z, fptr);
    //if (rtn_cnt != axial_crys_sq) {
    if (rtn_cnt != _tot_Z) {
      sprintf(ErrBuf, "Error writing crystal axial geometric file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      fclose(fptr);
      return(FAILURE);
    }
    fclose(fptr);
    
    /* Now the actual crystal efficiencies */
    strcpy(str0, _base_output_filename);
    strcat(str0, "_crystal_efficiencies.eff");
    /* Open the file by just doing a write with "wb" or "ab+" */
    if (_frame_count == 0) {
      fptr = fopen(str0, "wb");     /* Open the file */
    } else {
      fptr = fopen(str0, "ab+");     /* Open the file */
    }
    if (fptr == NULL) {                   /* A "real" problem now */
      sprintf(ErrBuf, "Error opening crystal efficiency file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE); 
    }
    sprintf(ErrBuf, "Writing crystal efficiency data - %s.", str0);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);   
    for (i = 0; i < _axial_crys; i++) {
      /* Output each ring */
      rtn_cnt = fwrite(&crys_hist[i * _crys_per_ring], sizeof(int), 
                       _crys_per_ring, fptr);
      if (rtn_cnt != _crys_per_ring) {
        sprintf(ErrBuf, "Error writing crystal efficiency file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
    }
    fclose(fptr);
    
    /* Check for singles being present */
    if (_singles_present) {
      /* Set number of singles rates in array */
      pmain_hdr->number_of_singles = _tot_blks;
      psub_hdr->number_of_singles = _tot_blks;
      /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
      /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */
      //if (_lambda != 0.0) {
        /* This is the "counts average" approach, based on NEMA */
      //  rtmp = _lambda * psub_hdr->frame_duration;
      //  if (rtmp == 0.0F) rtmp = 1.0F;
      //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
      //} else {
      //  rtmp = 1.0F;
      //}
      /* Store "mean" value for each block and clear them - find average also */
      savg = 0.0F;
      smax = 0.0F;
      for (i = 0; i < _tot_blks; i++) {
        if (singles_samples[i] > 0) {
          if (!_norm_sino_in) singles[i] = (singles[i]) / (float) singles_samples[i];
          psub_hdr->singles[i] = singles[i];
        } else {
          psub_hdr->singles[i] = 0.0;
        }
        /* Do the "raw" singles as well */
        if (raw_singles_samples[i] > 0) {
          if (!_norm_sino_in) raw_singles[i] = (raw_singles[i]) / (float) raw_singles_samples[i];
          psub_hdr->raw_singles[i] = raw_singles[i];
        } else {
          psub_hdr->raw_singles[i] = 0.0;
        }
        /* Get running total for overall average */
        savg += psub_hdr->singles[i];
        smax += psub_hdr->raw_singles[i];
        singles_samples[i] = 1;
      }
      /* Get average singles rates */
      savg = (savg / (float) _tot_blks);
      smax = (smax / (float) _tot_blks);
    } else {
      /* Set number of singles rates in array to "0" */
      pmain_hdr->number_of_singles = 0;
      psub_hdr->number_of_singles = 0;
      /* Get average singles rates */
      savg = 0.0F;
      smax= 0.0F;
    }
    /* Save average singles/cfds */
    avg_singles = savg;
    avg_cfds = smax;
    /* Output average singles rates, if needed */
    if (_debug & DEBUG_COMP_NORM) {
      /* Setup drive and directory */
      /*
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, "debug_singles.dat");
      */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_singles.dat");
      
      /* Open the file by just doing a write with "wb" or "ab+" */
      if (_frame_count == 0) {
        fptr = fopen(str0, "wb");     /* Open the file */
      } else {
        fptr = fopen(str0, "ab+");     /* Open the file */
      }
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening singles file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing singles data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      rtn_cnt = fwrite((char *) &avg_singles, sizeof(float), 1, fptr);
      if (rtn_cnt != 1) {
        sprintf(ErrBuf, "Error writing singles file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      rtn_cnt = fwrite((char *) &avg_cfds, sizeof(float), 1, fptr);
      if (rtn_cnt != 1) {
        sprintf(ErrBuf, "Error writing singles file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      rtn_cnt = fwrite((char *) singles, sizeof(float), 
                       _tot_blks, fptr);
      if (rtn_cnt != _tot_blks) {
        sprintf(ErrBuf, "Error writing singles file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      rtn_cnt = fwrite((char *) raw_singles, sizeof(float), 
                       _tot_blks, fptr);
      if (rtn_cnt != _tot_blks) {
        sprintf(ErrBuf, "Error writing singles file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
      
      /* Output crystal axial geometric components */
      if (!(_debug & DEBUG_INPUT_COMP_NORM)) {
        
        /* Output block crystal efficiencies */
        strcpy(str0, _base_output_filename);
        strcat(str0, "_block_crystal_efficiencies.txt");
        /* Open the file by just doing a write with "wt" or "at+" */
        if (_frame_count == 0) {
          fptr = fopen(str0, "wt");     /* Open the file */
        } else {
          fptr = fopen(str0, "at+");     /* Open the file */
        }
        if (fptr == NULL) {                   /* A "real" problem now */
          sprintf(ErrBuf, "Error opening block crystal efficiency file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE); 
        }
        sprintf(ErrBuf, "Writing block crystal efficiency data - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        
        /* It's all text - since it's so "small" */
        fprintf(fptr, " %d %f %f  Axial ", _frame_count, avg_singles, avg_cfds);
        for (i = 0; i < _axial_crys_per_blk; i++) {
          /* Output each efficiency */
          fprintf(fptr, " %f", axial_blk_crys_hist[i]);
        }
        fprintf(fptr, "  Transaxial ");
        for (i = 0; i < _trans_crys_per_blk; i++) {
          /* Output each efficiency */
          fprintf(fptr, " %f", transaxial_blk_crys_hist[i]);
        }
        fprintf(fptr, "\n");
        fclose(fptr);
      }
    
      /* On DEBUG_COMP_NORM, just return... */
      /* Free any arrays that have been created */
      //free_comp_norm_data(&comp_norm_data);
    
      /* Get time for full normalization processing */
      del_t = difftime(t1, t0);
      sprintf(ErrBuf, " Normalization processing time: %f secs.", del_t);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    
      //return(SUCCESS);
    }
   
    /* Now calculate the normalization for current span/ring difference */
    sprintf(ErrBuf, "Generating normalization from components.");
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Check for an "input" sinogram */
    //if (_norm_sino_in) {
      /* Clear the sinograms */
      for (i = 0; i < num_sinos; i++) {   
        ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
        tmp_ptr = &cur_sino[i * tot_sino_size];
        for (j = 0; j < _tot_Z; j++) {
          fzero(ftmp_ptr, sino_size);
          izero(tmp_ptr, sino_size);
          ftmp_ptr += sino_size;
          tmp_ptr += sino_size;
        }
      }
    //}
    /* Fill in the axial offset arrays */
    ftmp_ptr = fsino;
    tmp_ptr = cur_sino;
    
    /* Let's do this "differently" */
    if (FALSE) {
    /* Get the axial offset */
    for (ay = 0; ay < _axial_crys; ay++) {
      for (by = 0; by < _axial_crys; by++) {
        /* Get offset into axial plane histogram */
        if ((ay - by) >= 0) {
            axial_offset = (ay << axial_shft) + by;
            //axial_offset = (ay * _axial_crys) + by;
          } else {
            axial_offset = (by << axial_shft) + ay;
            //axial_offset = (by * _axial_crys) + ay;
        }
        ssrb_pl = ay + by;                  /* Get SSRB plane value */    
        if (_bin_type == SSRB) {
          if (_span == 1) ssrb_pl /= 2;     /* Check for directs only */
          del_off = ay - by;                /* Get ring diff */
          if (del_off < 0) del_off *= -1;   /* Absolutely */ 
          if (del_off <= _max_rd) {
            itmp = ssrb_pl * sino_size;     /* Set sinogram offset (plane) */ 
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
            del_off = ssrb_pl - ((_max_Z - z_elems[del_axis]) / 2);
            if (cur_axis < 0) {
              /* Set sinogram offset for negative axis */
              itmp = del_off + del_z[del_axis] + z_elems[del_axis];
            } else {
              /* Set sinogram offset */
              itmp = del_off + del_z[del_axis];
            }
            itmp *= sino_size;  /*  include sino size */ 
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
              itmp = del_off + del_z[del_axis] + z_elems[del_axis];
            } else {
              /* Set sinogram offset */
              itmp = del_off + del_z[del_axis];
            }
            itmp *= sino_size;  /*  include sino size */ 
          } 
        }
        
        /* Get the transaxial offset */
        itmpB = ((_crys_per_ring * 3) / 4);            /* Get starting crystals */
        /* "Fix" the intrinsic rotation due to block positioning */
        itmpB += _intrinsic_crystal_offset; 
        if (itmpB >= _crys_per_ring) itmpB -= _crys_per_ring;
        if (itmpB < 0) itmpB += _crys_per_ring;         /*   or the "other" way */
        itmpA = itmpB + 1;
        for (i = 0; i < nangs; i++) {
          ax = itmpA;                              /* Get starting crystals */
          bx = itmpB;
          for (j = 0; j < _crys_per_ring - 1; j++) {
            if (ax >= _crys_per_ring) ax -= _crys_per_ring; /* Get "correct" crystal */
            if (ax < 0) ax += _crys_per_ring;               /* Get "correct" crystal */
            if (bx >= _crys_per_ring) bx -= _crys_per_ring; /* Get "correct" crystal */
            if (bx < 0) bx += _crys_per_ring;               /* Get "correct" crystal */
    
            /* fprintf(stdout, "%d %d %d %d\n", j, i, ax, bx); */
    
            /* Do ONLY the selected range of projection elements */
            if ((j >= (del_trim - 1)) && (j < (_crys_per_ring - del_trim - 1))) {
              cur_pr = j - del_trim + 1;
              /*
              fprintf(stdout, " Angle: %d  proj: %d  ax: %d  bx: %d.\n", 
                              i, cur_pr, ax, bx);
              */
              /* Add norm value to others */
              //ftmp_ptr[itmp + (i * nprojs) + cur_pr] += ((fcrys_hist[(ay * _crys_per_ring) + ax] * 
              //                  fcrys_hist[(by * _crys_per_ring) + bx]) * 
              //                  faxial_avg[sino_offset[axial_offset]]);
              ftmp_ptr[itmp + (i * nprojs) + cur_pr] += ((fcrys_hist[(ay * _crys_per_ring) + ax] * 
                                fcrys_hist[(by * _crys_per_ring) + bx]));
            }
            if (((j / 2) * 2) == j) {
              ax++;
            } else {
              bx--;
            }
    
          }
          /* Increment crystal values for next angle */
          itmpA++;
          itmpB++;
        }
      }
    }
    } /* End of "FALSE" */
    
    /* This is MUCH better now */
    for (ay = 0; ay < _axial_crys; ay++) {
      for (by = ay; by < _axial_crys; by++) {
        /* Do a "quick" check on the ring difference */
        itmp = ay - by;
        if ((itmp <= _max_rd) && (-itmp <= _max_rd)) {
          for (ax = 0; ax < _crys_per_ring; ax++) {
            /* "Direct" axis needs to process ONLY a "single" set of transaxial LORs */
            if (ay == by) bx_start = ax;
            else bx_start = 0;
            for (bx = bx_start; bx < _crys_per_ring; bx++) {
              /* Do ONLY for "different" transaxial crystals */
              if (ax != bx) {
                r_theta = -1L;
                /* Get offsets */
                Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                         &calc_proj, &calc_theta, &calc_ring_diff);
                /* Sinogram position */
                itmp = calc_proj + nprojs_d2;
                if ((itmp >= 0) && (itmp < nprojs)) {
                  if ((calc_theta >= 0) && (calc_theta < nangs)) {
                    itmp += (calc_theta * nprojs);
                    r_theta = (int) itmp;
                  }
                }
      
                if (r_theta != -1) {
                  /* Get axial offset */
                  Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
                  /* Get offset into axial plane histogram */
                  if ((ay - by) == calc_ring_diff) {
                    itmp = (ay << axial_shft) + by;
                    axial_offset = (ay * _axial_crys) + by;
                  } else {
                    itmp = (by << axial_shft) + ay;
                    axial_offset = (by * _axial_crys) + ay;
                  }
                  sino_ptr = sino_offset[itmp];         /* Get axial offset */
                  if (sino_ptr != -1) { 
                    sino_ptr *= sino_size;
                    if ((sino_ptr >= 0) && (sino_ptr < tot_sino_size)) {
                      //itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                      //itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                      /* Get correction factor */
                      //itmp = calc_proj + nprojs_d2;
                      /* Get current "crystal" position in array */
                      //cur_view = (calc_theta % _trans_crys_per_blk) * nprojs;
                      /* Get efficiencies correction */
                      rtmp = (fcrys_hist[(ay * _crys_per_ring) + ax] * 
                                        fcrys_hist[(by * _crys_per_ring) + bx]);
                      ftmp_ptr[sino_ptr + r_theta] += rtmp;
                      tmp_ptr[sino_ptr + r_theta]++;
                    }
                  }
                }
              }
            }
          } 
        }
      }
    }
    /* Correct efficiency sinogram for # of LORs */
    for (i = 0; i < num_sinos; i++) {
      ftmp_ptr = &fsino[i * tot_sino_size];
      tmp_ptr = &cur_sino[i * tot_sino_size];
      for (j = 0; j < tot_sino_size; j++) {
        *ftmp_ptr = (*ftmp_ptr / (float) *tmp_ptr);
        //*ftmp_ptr = 1.0F;
        ftmp_ptr++;
        tmp_ptr++;
      }
    }
    if (FALSE) {        /* "Correction" of crystal interference and geometric correction */
    /* Clear "average" sinogram */
    fzero(avg_sino, (2 * sino_size));
    /* Now "correct" for the number of axial LORs */
    for (i = 0; i < num_sinos; i++) {
      /* Clear "axis" average */
      savg = 0.0F;
      for (j = 0; j < _nAxes; j++) {
        /* Clear "axis" count */
        scnts = 0.0F;
        itmpA = del_z[j];
        for (k = 0; k < z_elems[j]; k++) {
          /* Set pointers to sinos */
          itmp = (i * tot_sino_size) + ((del_z[j] + k) * sino_size);
          ftmp_ptr = &fsino[itmp];
          tmp_ptr = &cur_sino[itmp];
          /* Clear counts */
          scnts_tmp = 0.0F;
          for (l = 0; l < sino_size; l++) {
            rtmp = (float) *tmp_ptr;
            if (rtmp != 0.0F) *ftmp_ptr = (*ftmp_ptr / rtmp);
            else *ftmp_ptr = 1.0F;
            scnts_tmp += *ftmp_ptr;
            avg_sino[l] += *ftmp_ptr;
            ftmp_ptr++;
            tmp_ptr++;
          }
          /* Get average per plane and save it */
          scnts_tmp = (scnts_tmp / (float) sino_size);
          axial_prompt[itmpA + k] = scnts_tmp;
          /* Add it to "axis" count */
          scnts += scnts_tmp;
        }
        /* Get average per "axis", add it "total" and "normalize" axis to average */
        scnts = (scnts / (float) z_elems[j]);
        savg += scnts;
        if (scnts != 0.0F) scnts = (1.0F / scnts);
        else scnts = 1.0F;
        for (k = 0; k < z_elems[j]; k++) {
          rtmp = axial_prompt[itmpA + k];
          rtmp *= scnts;
          /* "Fix" axial correction */
          if (rtmp != 0.0F) faxial_avg[itmpA + k] = (faxial_avg[itmpA + k] * rtmp);
          else faxial_avg[itmpA + k] = 1.0F;
        }
        /* Save current axis "count" */
        axial_prompt[itmpA] = scnts;
        /* Check for "negative" axis */
        if (j != 0) {
          /* Clear "axis" count */
          scnts = 0.0F;
          itmpA = del_z[j] + z_elems[j];
          for (k = 0; k < z_elems[j]; k++) {
            /* Set pointers to sinos */
            itmp = (i * tot_sino_size) + ((del_z[j] + z_elems[j] + k) * sino_size);
            ftmp_ptr = &fsino[itmp];
            tmp_ptr = &cur_sino[itmp];
            /* Clear counts */
            scnts_tmp = 0.0F;
            for (l = 0; l < sino_size; l++) {
              rtmp = (float) *tmp_ptr;
              if (rtmp != 0.0F) *ftmp_ptr = (*ftmp_ptr / rtmp);
              else *ftmp_ptr = 1.0F;
              scnts_tmp += *ftmp_ptr;
              avg_sino[l] += *ftmp_ptr;
              ftmp_ptr++;
              tmp_ptr++;
            }
            /* Get average per plane and save it */
            scnts_tmp = (scnts_tmp / (float) sino_size);
            axial_prompt[itmpA + k] = scnts_tmp;
            /* Add it to "axis" count */
            scnts += scnts_tmp;
          }
          /* Get average per "axis", add it "total" and "normalize" axis to average */
          scnts = (scnts / (float) z_elems[j]);
          savg += scnts;
          if (scnts != 0.0F) scnts = (1.0F / scnts);
          else scnts = 1.0F;
          for (k = 0; k < z_elems[j]; k++) {
            rtmp = axial_prompt[itmpA + k];
            rtmp *= scnts;
            /* "Fix" axial correction */
            if (rtmp != 0.0F) faxial_avg[itmpA + k] = (faxial_avg[itmpA + k] * rtmp);
            else faxial_avg[itmpA + k] = 1.0F;
          }
          /* Save current axis "count" */
          axial_prompt[itmpA] = scnts;
        }
      }
      /* Get average across axes */
      savg = (savg / (float) ((2 * (_nAxes - 1)) + 1));
      /* "Normalize" across axes */
      for (j = 0; j < _nAxes; j++) {
        itmp = del_z[j];
        rtmp = axial_prompt[itmp] * savg;
        for (k = 0; k < z_elems[j]; k++) {
          if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
          else faxial_avg[itmp + k] = 1.0F;
        }
        /* Check for "negative" axis */
        if (j != 0) {
          itmp = del_z[j] + z_elems[j];
          rtmp = axial_prompt[itmp] * savg;
          for (k = 0; k < z_elems[j]; k++) {
            if (rtmp != 0.0F) faxial_avg[itmp + k] = (faxial_avg[itmp + k] / rtmp);
            else faxial_avg[itmp + k] = 1.0F;
          }
        }
      }
    }
    /* "Correct" crystal interference and geometric correction */
    /* Clear "average" profile */
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = 0.0F;
    }
    /* Find average profile */
    for (i = 0; i < nangs; i++) {
      itmp = i * nprojs;
      for (j = 0; j < nprojs; j++) {
        crys_inter_prompt[j] += avg_sino[itmp + j];
      }
    }
    rtmp = (float) nangs;
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = (crys_inter_prompt[i] / rtmp);
    }
    /* Find "average" sinogram */
    ftmp_ptr = &avg_sino[sino_size];
    for (i = 0; i < nangs; i++) {
      itmp = i * nprojs;
      for (j = 0; j < nprojs; j++) {
        if (crys_inter_prompt[j] != 0.0F) {
          ftmp_ptr[itmp + j] = (avg_sino[itmp + j] / crys_inter_prompt[j]);
        } else {
          ftmp_ptr[itmp + j] = 1.0F;
        }
      }
    }
    
    /* Clear crystal interference array */
    for (i = 0; i < study_inter_cnt; i++) {
      crys_inter_delay_prompt[i] = 0.0F;
    }
    /* Calculate the crystal interference pattern and average */
    for (i = 0; i < nangs; i++) {
      /* Get current "crystal" position in array */
      cur_view = (i % _trans_crys_per_blk) * nprojs;
      itmp = i * nprojs;
      for (j = 0; j < nprojs; j++) {
        crys_inter_delay_prompt[cur_view + j] += ftmp_ptr[itmp + j];
      }
    }
    /* Make it the "average" */
    rtmp = (float) nangs / (float) _trans_crys_per_blk;
    for (i = 0; i < study_inter_cnt; i++) {
      crys_inter_delay_prompt[i] = (crys_inter_delay_prompt[i] / rtmp);
      /* "Correct" crystal interference correction */
      if (crys_inter_delay_prompt[i] != 0.0F) crys_inter[i] = 
                                                (crys_inter[i] * crys_inter_delay_prompt[i]);
      else crys_inter[i] = 1.0F;
    }
    
    /* Check for output of component norm into binary data file */
    if (_debug & DEBUG_COMP_NORM) {
      /* Setup output filename */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_crys_inter_corr.dat");
      /* Open the file by just doing a write with "wb" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing crystal interference data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      rtn_cnt = fwrite((char *) crys_inter, sizeof(float), 
                       study_inter_cnt, fptr);
      if (rtn_cnt != study_inter_cnt) {
        sprintf(ErrBuf, "Error writing crystal interference file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
    }
    
    
    /* Correct "average" sinogram for crystal interference pattern and 
         calculate correction for geometry */
    sprintf(ErrBuf, "Calculating geometric correction.");
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Clear geometric profile */
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = 0.0F;
    }
    for (i = 0; i < nangs; i++) {
      itmp = i * nprojs;
      /* Get current "crystal" position in array */
      cur_view = (i % _trans_crys_per_blk) * nprojs;
      for (j = 0; j < nprojs; j++) {
        if (crys_inter[cur_view + j] != 0.0F) {
          crys_inter_prompt[j] += (avg_sino[itmp + j] / crys_inter_delay_prompt[cur_view + j]);
        } else {
          crys_inter_prompt[j] += 1.0F;
        }
      }
    }
    savg = 0.0;
    rtmp = (float) nangs;
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = (crys_inter_prompt[i] / rtmp);
      savg += crys_inter_prompt[i];
    }
    /* Find the average */
    savg = (savg / (float) nprojs);
    for (i = 0; i < nprojs; i++) {
      crys_inter_prompt[i] = (crys_inter_prompt[i] / savg);
      /* "Correct" geometric correction */
      if (crys_inter_prompt[i] != 0.0F) crys_avg[i] = 
                                                (crys_avg[i] * crys_inter_prompt[i]);
      else crys_avg[i] = 1.0F;
    }
    /* Check for output of component norm into binary data file */
    if (_debug & DEBUG_COMP_NORM) {
      /* Setup drive and directory */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_geo_corr.dat");
      /* Open the file by just doing a write with "wb" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening corrected geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE);
      }
      fprintf(stdout, "Writing corrected geometric profile data - %s.\n", str0);
      rtn_cnt = fwrite((char *) crys_avg, sizeof(float), 
                       nprojs, fptr);
      if (rtn_cnt != nprojs) {
        sprintf(ErrBuf, "Error writing corrected geometric profile file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
    }
    
    
    /* Output "corrected" crystal axial geometric components, if needed */
    if (_debug & DEBUG_COMP_NORM) {
      /* Setup drive and directory */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_crys_axial_geo_corr.dat");
      /* Open the file by just doing a write with "wb" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening corrected crystal axial geometric file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing corrected crystal axial geometric data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      //rtn_cnt = fwrite((char *) faxial_avg, sizeof(float), 
      //                 axial_crys_sq, fptr);
      rtn_cnt = fwrite((char *) faxial_avg, sizeof(float), 
                       _tot_Z, fptr);
      //if (rtn_cnt != axial_crys_sq) {
      if (rtn_cnt != _tot_Z) {
        sprintf(ErrBuf, "Error writing corrected crystal axial geometric file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
    }
        
    }       /* End of FALSE for "Correction" of crystal interference and geometric correction */
    
    /* Check for output of detector efficiency norm into file */
    if ((_debug & DEBUG_COMP_NORM) && (_eff_ptr != NULL)) {
      /* Set output filename */
      strcpy(str0, _base_output_filename);
      strcat(str0, "_");
      strcat(str0, det_norm_file);
      
      sprintf(ErrBuf, "Opening detector eff norm file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      /* Open the file by just doing a write with "w+b" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening detector eff norm file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any arrays that have been created */
        free_comp_norm_data(&comp_norm_data);
        return(FAILURE);
      }
      sprintf(ErrBuf, "Writing detector eff norm data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      /* Output each detector efficiency sinogram */
      for (i = 0; i < num_sinos; i++) {   
        ftmp_ptr = &fsino[i * tot_sino_size];   /* Set pointers to sinos */
        for (j = 0; j < _tot_Z; j++) {
          rtn_cnt = fwrite(ftmp_ptr, sizeof(float), sino_size, fptr);
          if (rtn_cnt != sino_size) {       /* A "real" problem now */
            sprintf(ErrBuf, "Error writing detector eff norm file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            fclose(fptr);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
          ftmp_ptr += sino_size;
        }
      }
      fclose(fptr);  
    }
    
    /* "parallax" correction */
    sprintf(ErrBuf, "Calculating parallax correction.");
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    Setup_Model_Radial_Correction(_pModel, nprojs, pmain_hdr->lld, pmain_hdr->uld, 
                                  pl_src, FALSE, FALSE);
    /* Output the inverted parallax profile */
    strcpy(str0, _base_output_filename);
    strcat(str0, "_parallax.dat");
    /* Open the file by just doing a write with "w+b" */
    fptr = fopen(str0, "wb");     /* Open the file */
    if (fptr == NULL) {                   /* A "real" problem now */
      sprintf(ErrBuf, "Error opening parallax correction file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE);
    }
    sprintf(ErrBuf, "Writing parallax correction data - %s.", str0);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    rtn_cnt = fwrite((char *) pl_src, sizeof(float), nprojs, fptr);
    if (rtn_cnt != nprojs) {                   /* A "real" problem now */ 
      sprintf(ErrBuf, "Error writing parallax correction file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf); 
      fprintf(stderr, "%s\n", ErrBuf);
      fclose(fptr);
      /* Free any arrays that have been created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE); 
    }
    fclose(fptr);
    
    /* Now "correct" for geometry and compute actual norm "blank" */
    for (i = 0; i < num_sinos; i++) {
      smin = LARGEF;              /* Reset all min, max, etc. */
      smax = NLARGEF;
      scnts = 0.0F;
      savg = 0.0F;
      for (ii = 0; ii < _nAxes; ii++) {
        itmp = del_z[ii];
        ftmp_ptr = &fsino[(i * tot_sino_size) + (itmp * sino_size)];   /* Set pointers to sinos */
        for (j = 0; j < z_elems[ii]; j++) {
          scnts_tmp = 0.0F;
          angle_ptr = &angle_avg[(itmp + j) * nangs];
          for (k = 0; k < nangs; k++) {
            /* Get current "crystal" position in array */
            cur_view = (k % _trans_crys_per_blk) * nprojs;
            for (l = 0; l < nprojs; l++) {
              rtmp = angle_ptr[k] * faxial_avg[itmp + j] * crys_avg[l] * 
                     crys_inter[cur_view + l] * (*ftmp_ptr) * pl_src[l];
              if (rtmp <= 0.0F) rtmp = 0.0F;
              //if (rtmp > MIN_NORM) *ftmp_ptr = 1.0F / rtmp;
              //else *ftmp_ptr = _out_of_bounds_norm;
              if (*ftmp_ptr < smin) smin = *ftmp_ptr;
              if (*ftmp_ptr > smax) smax = *ftmp_ptr;
              scnts_tmp += rtmp;
              *ftmp_ptr = rtmp;
              ftmp_ptr++;
            }
          }
          savg += (scnts_tmp / (float) sino_size);
          scnts += scnts_tmp;
          //itmp++;
        }
        if (ii != 0) {
          itmp = del_z[ii] + z_elems[ii];
          ftmp_ptr = &fsino[(i * tot_sino_size) + (itmp * sino_size)];   /* Set pointers to sinos */
          for (j = 0; j < z_elems[ii]; j++) {
            scnts_tmp = 0.0F;
            angle_ptr = &angle_avg[(itmp + j) * nangs];
            for (k = 0; k < nangs; k++) {
              /* Get current "crystal" position in array */
              cur_view = (k % _trans_crys_per_blk) * nprojs;
              for (l = 0; l < nprojs; l++) {
                rtmp = angle_ptr[k] * faxial_avg[itmp + j] * crys_avg[l] * 
                       crys_inter[cur_view + l] * (*ftmp_ptr) * pl_src[l];
                if (rtmp <= 0.0F) rtmp = 0.0F;
                //if (rtmp > MIN_NORM) *ftmp_ptr = 1.0F / rtmp;
                //else *ftmp_ptr = _out_of_bounds_norm;
                if (*ftmp_ptr < smin) smin = *ftmp_ptr;
                if (*ftmp_ptr > smax) smax = *ftmp_ptr;
                scnts_tmp += rtmp;
                *ftmp_ptr = rtmp;
                ftmp_ptr++;
              }
            }
            savg += (scnts_tmp / (float) sino_size);
            scnts += scnts_tmp;
            //itmp++;
          }
        }
      }
      sprintf(ErrBuf, "  Min: %f  Max: %f  Total: %f  Avg: %f .", 
                      smin, smax, scnts, savg);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    } 
    
    nrm_smooth = Gauss;
    /* Run through each "axis" and smooth in the RZ direction */
    if (FALSE) {
    //for (j = 0; j < _Smooth_Iters; j++) {
    //  if (_verbose) fprintf(stdout, "  Iteration %d.\n", j);
      /* Point to the float blank array */
      ftmp_ptr = fsino;
      for (k = 0; k < _nAxes; k++) {
        /* Smooth using a threshold */
        //ErrStr = threshold_convolve_3D(ftmp_ptr, ftmp_ptr, 
        //            nprojs, nangs, z_elems[k], 
        //            nrm_smooth, nrm_smooth, nrm_smooth, 
        //            -1, -1, -1, nrm_smooth_Threshold);
        /* Just smooth */
        ErrStr = convolve_3D(ftmp_ptr, ftmp_ptr, 
                    nprojs, nangs, z_elems[k], 
                    nrm_smooth, NoConvType, NoConvType, 
                    -1, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Move the pointer */
        ftmp_ptr += (z_elems[k] * sino_size);
        /* Check for oblique axis */
        if (k != 0) {
          /* Smooth using a threshold */
          //ErrStr = threshold_convolve_3D(ftmp_ptr, ftmp_ptr, 
          //            nprojs, nangs, z_elems[k], 
          //            nrm_smooth, nrm_smooth, nrm_smooth, 
          //            -1, -1, -1, nrm_smooth_Threshold);
          /* Just smooth */
          ErrStr = convolve_3D(ftmp_ptr, ftmp_ptr, 
                      nprojs, nangs, z_elems[k], 
                      nrm_smooth, NoConvType, NoConvType, 
                      -1, -1, -1);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          }
          /* Move the pointer */
          ftmp_ptr += (z_elems[k] * sino_size);
        }
      }
    }
    
    /* Just a "test" for norm output */
    //if (FALSE) {
    /* It's just an inversion */
    for (i = 0; i < num_sinos; i++) {
      smin = LARGEF;              /* Reset all min, max, etc. */
      smax = NLARGEF;
      scnts = 0.0F;
      savg = 0.0F;
      off_Z = 0;
      for (j = 0; j < nSegs; j++) {
        /* Clear current average count */
        avg_seg_cnt[j] = 0.0F;
        cur_Axis = (j + 1) / 2;     /* Get current axis */
        /* Get # of planes in current segment */
        if (j == 0) cur_Z = _max_Z;
        else cur_Z = z_elems[cur_Axis];
        for (k = 0; k < cur_Z; k++) {
          /* Clear current average count */
          avg_Z_cnt[k] = 0.0F;
          for (l = 0; l < nangs; l++) {
            /* Clear current average count */
            avg_theta_cnt[l] = 0.0F;
            scnts_tmp = 0.0F;
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                            ((off_Z + k) * sino_size) + 
                            (l * nprojs)];
            for (ii = 0; ii < nprojs; ii++) {
              rtmp = *ftmp_ptr;
              if (rtmp <= 0.0F) rtmp = 0.0F;
              if (rtmp < smin) smin = rtmp;
              if (rtmp > smax) smax = rtmp;
              scnts_tmp += rtmp;
              tmp_ptr++;
              ftmp_ptr++;
            }
            /* Calculate "theta" mean and set norm */
            avg_theta_cnt[l] = scnts_tmp / (float) nprojs;
            /* Add to "plane" mean */
            avg_Z_cnt[k] += avg_theta_cnt[l];
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                            ((off_Z + k) * sino_size) + 
                            (l * nprojs)];
            /* Set current theta norms... */
            for (ii = 0; ii < nprojs; ii++) {
              if (avg_theta_cnt[l] > 0.0F) {
                *ftmp_ptr = (*ftmp_ptr / avg_theta_cnt[l]);
              } else {
                *ftmp_ptr = 0.0F;
              }
              if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0F;
              ftmp_ptr++;
            }
          }
          /* Calculate current "plane" mean and set norm */
          avg_Z_cnt[k] = (avg_Z_cnt[k] / (float) nangs);
          /* Add to "segment" mean */
          avg_seg_cnt[j] += avg_Z_cnt[k];
          /* "Fix" norm for all angles */
          for (l = 0; l < nangs; l++) {
            /* Calculate current "theta" norm...  */
            if (avg_Z_cnt[k] > 0.0F) {
              avg_theta_cnt[l] = (avg_theta_cnt[l] / avg_Z_cnt[k]);
            } else {
              avg_theta_cnt[l] = 0.0F;
            }
            /* Get pointer to current position */
            ftmp_ptr = &fsino[(i * tot_sino_size) + 
                            ((off_Z + k) * sino_size) + 
                            (l * nprojs)];
            /* Set current theta norms... */
            for (ii = 0; ii < nprojs; ii++) {
              *ftmp_ptr = (*ftmp_ptr * avg_theta_cnt[l]);
              if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
              ftmp_ptr++;
            }
          }
        }
        /* Calculate current "segment" mean and set norm */
        avg_seg_cnt[j] = (avg_seg_cnt[j] / (float) cur_Z);
        /* Add to current "sino" mean */
        savg += avg_seg_cnt[j];
        /* "Fix" norm for all planes... */
        for (k = 0; k < cur_Z; k++) {
          /* Calculate current "plane" norm */
          avg_Z_cnt[k] = (avg_Z_cnt[k] / avg_seg_cnt[j]);
          /* Get pointer to current position */
          ftmp_ptr = &fsino[(i * tot_sino_size) + 
                          ((off_Z + k) * sino_size)];
          /* Set current sinogram norms... */
          for (l = 0; l < sino_size; l++) {
            *ftmp_ptr = (*ftmp_ptr * avg_Z_cnt[k]);
            if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
            ftmp_ptr++;
          }
        }
        /* Get "new" offset */
        off_Z += cur_Z;
      }
      /* Calculate current "sinogram" mean and set norm */
      savg = (savg / (float) nSegs);
      /* Zero offset */
      off_Z = 0;
      /* "Fix" norm for all segments */
      for (j = 0; j < nSegs; j++) {
        cur_Axis = (j + 1) / 2;     /* Get current axis */
        /* Get # of planes in current segment */
        if (j == 0) cur_Z = _max_Z;
        else cur_Z = z_elems[cur_Axis];
        /* Calculate current "segment" norm */
        if (savg > 0.0) {
          avg_seg_cnt[j] = avg_seg_cnt[j] / savg;
        } else {
          avg_seg_cnt[j] = 0.0;
        }
        /* Get pointer to current position */
        ftmp_ptr = &fsino[(i * tot_sino_size) + 
                          (off_Z * sino_size)];
        /* Set current segment norms... */
        for (k = 0; k < cur_Z; k++) {
          for (l = 0; l < nangs; l++) {
            for (ii = 0; ii < nprojs; ii++) {
              *ftmp_ptr = (*ftmp_ptr * avg_seg_cnt[j]);
              if (*ftmp_ptr < MIN_NORM) *ftmp_ptr = 0.0;
              ftmp_ptr++;
            }
          }
        }
        /* Get "new" offset */
        off_Z += cur_Z;
      }
    }
    
    //}   /* End of Just a "test" for norm output */
    
    
    if (_pblank_info != NULL) {
      sprintf(ErrBuf, "Writing blank sinogram and normalization.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf); 
    } else {
      sprintf(ErrBuf, "Writing normalization.");  
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);  
    }
    /* Check for input Blank sinogram for generating norm */
    if (_norm_sino_in) {
      /* Copy current input Blank subheader to norm subheader */
      ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, psub_hdr);
      if (ErrStr != NULL) {
        sprintf(ErrBuf, "Error copying Blank subheader to norm subheader.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);
      }
      /* "Clear" the gating factor */
      gating_factor = 1.0F;
      /* Data file pointer */
      Update_Data_Pointer(pnorm_info);
    } else  {
      /* Set subheader to current values */
      /* Data file pointer */
      Update_Data_Pointer(pnorm_info);
      /* Frame start time (start of study = 0) */
      psub_hdr->frame_start = (float) _frame_time / _time_ticks;            
      /*   and time in "frame", both in secs */
      //psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      // DFN 07/29/04 Corrected factor for gating time, yet again
      // DFN 07/19/04 Corrected factor for gating time
      //psub_hdr->frame_duration = (float) _hist_time / _time_ticks;
      // DFN 06/11/03 Added correct support for gating time
      psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      if (_use_gating) {
        if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
        else gating_factor = 1.0F;
      } else {  
        // DFN 07/29/04 Adjust factor for "true" histogramming time
        if (_hist_time > 0) {
          gating_factor = ((float) _cur_time / (float) _hist_time);
        } else {
          gating_factor = 1.0F;
        }
      }
      // DFN 06/11/03 Added correct support for gating time 
      /*
      if (_use_gating) {
        psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      } else {
        psub_hdr->frame_duration = (float) _hist_time / _time_ticks;
      }
      */
      /* Store "current" absolute bed position */
      psub_hdr->bed_offset = _horiz_bed_pos;
      psub_hdr->end_bed_offset = _horiz_bed_pos;      /* Static bed position */
      psub_hdr->vertical_bed_offset = _vert_bed_pos;
      /* Store prompts, delays, and trues counters */
      psub_hdr->prompts = _prompt_counter;
      psub_hdr->delays = _delay_counter;
      psub_hdr->trues = _true_counter;
      /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
      psub_hdr->unhist_prompts = _unhist_prompt_counter;
      psub_hdr->unhist_delays = _unhist_delay_counter;
      psub_hdr->unhist_trues = _unhist_true_counter;
      /* Check prompts "total" */
      if ((_prompt_counter + _unhist_prompt_counter) > _prompt_counts_total) {
        _prompt_counts_total = (_prompt_counter + _unhist_prompt_counter);
      }
      psub_hdr->raw_prompts = _prompt_counts_total;
      /* Make sure that the CC delays are >= total */
      if ((_delay_counter + _unhist_delay_counter) > _delay_counts_total) {
        _delay_counts_total = (_delay_counter + _unhist_delay_counter);
      }
      psub_hdr->raw_delays = _delay_counts_total;
      psub_hdr->raw_trues = _prompt_counts_total - _delay_counts_total;
      /* DFN 05/13/03 Added support for prompt/delay rates */
      psub_hdr->prompts_rate = _prompt_rate;
      psub_hdr->delays_rate = _delay_rate;
      /* Check for singles being present */
      if (_singles_present) {
        /* Set number of singles rates in array */
        pmain_hdr->number_of_singles = _tot_blks;
        psub_hdr->number_of_singles = _tot_blks;
        /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
        /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
        //if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA */
        //  rtmp = _lambda * psub_hdr->frame_duration;
        //  if (rtmp == 0.0F) rtmp = 1.0F;
        //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
        //} else {
        //  rtmp = 1.0F;
        //}
        /* Store "mean" value for each block and clear them */
        for (i = 0; i < _tot_blks; i++) {
          if (singles_samples[i] > 0) {
            psub_hdr->singles[i] = (singles[i]) / 
                                   (float) singles_samples[i];
          } else {
            psub_hdr->singles[i] = 0.0;
          }
          /* Do the "raw" singles as well */
          if (raw_singles_samples[i] > 0) {
            psub_hdr->raw_singles[i] = (raw_singles[i]) / 
                                       (float) raw_singles_samples[i];
          } else {
            psub_hdr->raw_singles[i] = 0.0;
          }
        }
      } else {
        /* Set number of singles rates in array to "0" */
        pmain_hdr->number_of_singles = 0;
        psub_hdr->number_of_singles = 0;
      }
    }
    /* Check and calculate decay factor */       
    if (_lambda != 0.0) {
      /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
      rtmp = _lambda * psub_hdr->frame_duration;
      if (rtmp == 0.0F) {
        sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);
      }
      decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                     (1.0F - (float) exp(-rtmp));
      psub_hdr->decay_correction = decay_factor;
    } else {
      decay_factor = 1.0F;
      psub_hdr->decay_correction = 1.0F;
    }
    /* Get the scale factor - normalization SHOULD NOT have a scale factor, except for "span" */
    itmp = 0;
    itmpA = _axial_crys;
    itmpB = (_span + 1) / 2;
    for (i = 0; i < itmpB; i++) {
      if (i == 0) itmp += itmpA;
      else itmp += (2 * itmpA);
      itmpA--;
    }
    psub_hdr->scale_factor = ((float) ((3 * _axial_crys) - 2) / (float) itmp) * direct_corr;
    // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
    psub_hdr->scale_factor *= (decay_factor * gating_factor);
    /* Update "blank" headers, if needed */
    if (_pblank_info != NULL) {
      /* Check for input Blank sinogram for norm */
      if (_norm_sino_in) {
        /* Copy current input Blank subheader to "remapped" blank subheader */
        ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, &_pblank_info->sub_hdr);
        if (ErrStr != NULL) {
          sprintf(ErrBuf, "Error copying Blank subheader to norm subheader.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        /* "Clear" the gating factor */
        gating_factor = 1.0F;
        /* Data file pointer */
        Update_Data_Pointer(_pblank_info);
        /* Get the scale factor - list mode SHOULD NOT have a scale factor */
        //_pblank_info->sub_hdr.scale_factor = 1.0;
      } else {
        /* Data file pointer */
        Update_Data_Pointer(_pblank_info);
        /* Frame start time (start of study = 0) */
        _pblank_info->sub_hdr.frame_start = (float) _frame_time / _time_ticks;            
        /*   and time in "frame", both in secs */
        //_pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        // DFN 07/29/04 Corrected factor for gating time, yet again
        // DFN 07/19/04 Corrected factor for gating time
        //_pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
        // DFN 06/11/03 Added correct support for gating time
        _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        if (_use_gating) {
          if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
          else gating_factor = 1.0F;
        } else {
          gating_factor = 1.0F;
        }  
        // DFN 07/29/04 Adjust factor for "true" histogramming time
        if (_hist_time > 0) {
          gating_factor *= ((float) _cur_time / (float) _hist_time);
        }
        // DFN 06/11/03 Added correct support for gating time 
        /*
        if (_use_gating) {
          _pblank_info->sub_hdr.frame_duration = (float) _cur_time / _time_ticks;
        } else {
          _pblank_info->sub_hdr.frame_duration = (float) _hist_time / _time_ticks;
        }
        */
        /* Store "current" absolute bed position */
        _pblank_info->sub_hdr.bed_offset = _horiz_bed_pos;
        _pblank_info->sub_hdr.end_bed_offset = _horiz_bed_pos;    /* Static bed position */
        _pblank_info->sub_hdr.vertical_bed_offset = _vert_bed_pos;
        /* Store prompts, delays, and trues counters */
        _pblank_info->sub_hdr.prompts = _prompt_counter;
        _pblank_info->sub_hdr.delays = _delay_counter;
        _pblank_info->sub_hdr.trues = _true_counter;
        /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
        _pblank_info->sub_hdr.unhist_prompts = _unhist_prompt_counter;
        _pblank_info->sub_hdr.unhist_delays = _unhist_delay_counter;
        _pblank_info->sub_hdr.unhist_trues = _unhist_true_counter;
        _pblank_info->sub_hdr.raw_prompts = _prompt_counts_total;
        _pblank_info->sub_hdr.raw_delays = _delay_counts_total;
        _pblank_info->sub_hdr.raw_trues = _prompt_counts_total - _delay_counts_total;
        /* DFN 05/13/03 Added support for prompt/delay rates */
        _pblank_info->sub_hdr.prompts_rate = _prompt_rate;
        _pblank_info->sub_hdr.delays_rate = _delay_rate;
        /* Check for singles being present */
        if (_singles_present) {
          /* Set number of singles rates in array */
          _pblank_info->main_hdr.number_of_singles = _tot_blks;
          _pblank_info->sub_hdr.number_of_singles = _tot_blks;
          /* DFN 07/07/04  Decay correcting singles is not appropriate for deadtime, etc. */
          /* DFN 03/17/04  Check and calculate decay factor DURING FRAME for singles */       
          //if (_lambda != 0.0) {
            /* This is the "counts average" approach, based on NEMA */
          //  rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
          //  if (rtmp == 0.0F) rtmp = 1.0F;
          //  else rtmp = (rtmp / (1.0F - (float) exp(-rtmp)));
          //} else {
          //  rtmp = 1.0F;
          //}
          /* Store "mean" value for each block and clear them */
          for (i = 0; i < _tot_blks; i++) {
            if (singles_samples[i] > 0) {
              _pblank_info->sub_hdr.singles[i] = (singles[i]) / 
                                                 (float) singles_samples[i];
            } else {
              _pblank_info->sub_hdr.singles[i] = 0.0;
            }
            /* Do the "raw" singles as well */
            if (raw_singles_samples[i] > 0) {
              _pblank_info->sub_hdr.raw_singles[i] = (raw_singles[i]) / 
                                         (float) raw_singles_samples[i];
            } else {
              _pblank_info->sub_hdr.raw_singles[i] = 0.0;
            }
          }
          /* Check for deadtime correction - singles SHOULD be available */
          /* Check for global estimate */
          if (_deadtime_type == GlobalSinglesEst) {
            /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
            /* Compute deadtime correction using non-paralyzable model */
            _pblank_info->sub_hdr.deadtime_correction = 
                        Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
            /* Deadtime correction should always be >= 1.0F */
            if (_pblank_info->sub_hdr.deadtime_correction < 1.0F) 
                                      _pblank_info->sub_hdr.deadtime_correction = 1.0;
            /* Put deadtime correction into current scale factor */
            _pblank_info->sub_hdr.scale_factor *= _pblank_info->sub_hdr.deadtime_correction;
          }
        } else {
          /* Set number of singles rates in array to "0" */
          _pblank_info->main_hdr.number_of_singles = 0;
          _pblank_info->sub_hdr.number_of_singles = 0;
        }
      }
      /* Check and calculate decay factor */       
      if (_lambda != 0.0) {
        /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
        rtmp = _lambda * _pblank_info->sub_hdr.frame_duration;
        if (rtmp == 0.0F) {
          sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        decay_factor = ((float) exp(_lambda * psub_hdr->frame_start) * rtmp) / 
                       (1.0F - (float) exp(-rtmp));
        _pblank_info->sub_hdr.decay_correction = decay_factor;
      } else {
        decay_factor = 1.0F;
        _pblank_info->sub_hdr.decay_correction = 1.0F;
      }
      /* Get the scale factor - normalization SHOULD NOT have a scale factor, except for "span" */
      itmp = 0;
      itmpA = _axial_crys;
      itmpB = (_span + 1) / 2;
      for (i = 0; i < itmpB; i++) {
        if (i == 0) itmp += itmpA;
        else itmp += (2 * itmpA);
        itmpA--;
      }
      _pblank_info->sub_hdr.scale_factor = ((float) ((3 * _axial_crys) - 2) / (float) itmp) * direct_corr;
      // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration"
      _pblank_info->sub_hdr.scale_factor *= (gating_factor / _randoms_scale_factor);
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      for (j = 0; j < num_sinos; j++) {
        lmin = MAX_POS_INT32;                /* Minimum value in blank frame */
        lmax = MAX_NEG_INT32;                /* Maximum value in blank frame */
        blmin = LARGEF;                      /* Minimum value in blank frame */
        blmax = NLARGEF;                     /* Maximum value in blank frame */
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        for (k = 0; k < _tot_Z; k++) {
          /* Output each blank sinogram, if needed */
          if (_pblank_info != NULL) {
            /* Get pointer to current sinogram */
            ftmp_ptr = &fsino[((((i * num_sinos) + j) * _tot_Z) + k) * 
                               sino_size];
            /* Check for remapping */
            if (_remap) {
              remap_sinogram((char *) ftmp_ptr, PROC_FLOAT);
              ftmp_ptr = _remap_fsino;
              /* Check for min and max in this plane */
              for (l = 0; l < out_sino_size; l++) {
                if (ftmp_ptr[l] < blmin) blmin = ftmp_ptr[l];     /* Minimum? */
                if (ftmp_ptr[l] > blmax) blmax = ftmp_ptr[l];     /* Maximum? */
              }
              /* Output each blank sinogram */
              ErrStr = Data_Write(_pblank_info, (char *) ftmp_ptr, 
                                  PROC_FLOAT, (unsigned int) out_sino_size);
            } else {
              /* Check for min and max in this plane */
              for (l = 0; l < out_sino_size; l++) {
                if (ftmp_ptr[l] < blmin) blmin = ftmp_ptr[l];     /* Minimum? */
                if (ftmp_ptr[l] > blmax) blmax = ftmp_ptr[l];     /* Maximum? */
              }
              /* Output each blank sinogram */
              ErrStr = Data_Write(_pblank_info, (char *) ftmp_ptr, 
                                  PROC_FLOAT, (unsigned int) out_sino_size);
            }
            /* Check for errors */        
            if (ErrStr != NULL) {
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
              fprintf(stderr, "%s\n", ErrStr);
              /* Free any arrays that have been created */
              free_comp_norm_data(&comp_norm_data);
              return(FAILURE);
            }
          }
          /* Get pointer to current sinogram */
          ftmp_ptr = &fsino[((((i * num_sinos) + j) * _tot_Z) + k) * 
                             sino_size];
          for (l = 0; l < sino_size; l++) {
            rtmp = ftmp_ptr[l];
            if (rtmp > MIN_NORM) rtmp = (1.0F / rtmp);
            else rtmp = _out_of_bounds_norm;
            ftmp_ptr[l] = rtmp;
          }
          /* Check for remapping */
          if (_remap) {
            remap_sinogram((char *) ftmp_ptr, PROC_FLOAT);
            ftmp_ptr = _remap_fsino;
          }
          /* Check for min and max in this plane */
          for (l = 0; l < out_sino_size; l++) {
            if (ftmp_ptr[l] < frmin) frmin = ftmp_ptr[l];     /* Minimum? */
            if (ftmp_ptr[l] > frmax) frmax = ftmp_ptr[l];     /* Maximum? */
          }
          /* Output each "float" sinogram */
          ErrStr = Data_Write(pnorm_info, (char *) ftmp_ptr, 
                              PROC_FLOAT, (unsigned int) out_sino_size);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          }
        }
        /* "frame" done, so update "header" for blank, if needed */
        if (_pblank_info != NULL) {
          _pblank_info->sub_hdr.minimum = blmin / _randoms_scale_factor;           /* Minimum value in frame */
          _pblank_info->sub_hdr.maximum = blmax / _randoms_scale_factor;           /* Maximum value in frame */
          // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
          /* "frame" done, so update "header" */
          ErrStr = Frame_End(_pblank_info, 
                             _frame_count, local_events[j], _output_gating_bin, _bed);
          
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            /* Free any arrays that have been created */
            free_comp_norm_data(&comp_norm_data);
            return(FAILURE);
          } 
        }
        psub_hdr->minimum = frmin;             /* Minimum value in frame */
        psub_hdr->maximum = frmax;             /* Maximum value in frame */
        /* "frame" done, so update "header" for normalization */
        /*   Check for input Blank sinogram... */
        if (_norm_sino_in) {
          ErrStr = Frame_End(pnorm_info, 
                             _input_frame, _input_event, _input_gate, _input_bed);
        } else {
          // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
          /* "frame" done, so update "header" */
          ErrStr = Frame_End(pnorm_info, 
                             _frame_count, local_events[j], _output_gating_bin, _bed);
        }
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          /* Free any arrays that have been created */
          free_comp_norm_data(&comp_norm_data);
          return(FAILURE);
        }
      }
    }

    
    /* Get time for writing normalization */
    time(&t2);
    del_t = difftime(t2, t1);
    sprintf(ErrBuf, " Normalization writing time: %f secs.", del_t);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    /* Free any arrays that have been created */
    free_comp_norm_data(&comp_norm_data);

    _frame_count++;                   /* Increment frame count */
    
    /* Get time for full normalization processing */
    del_t = difftime(t2, t0);
    sprintf(ErrBuf, " Normalization processing time: %f secs.", del_t);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    return(SUCCESS);
}

