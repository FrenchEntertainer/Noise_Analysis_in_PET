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
**   $Archive:   //CMSServer/PVCS/CCM/archives/Projects/Common/hist/hist_sino.c-arc  $
**  $Workfile:   hist_sino.c  $
**    $Author:   newport  $
**  $Revision:   1.1  $
**      $Date:   Apr 05 2005 14:25:54  $
**   $Modtime:   Apr 05 2005 10:58:06  $
**
*******************************************************************************/


/*

   hist_sino.c
   
    This file contains subroutines to handle histogramming and output of sinograms.
   
   NOTE: microPET is a registered trademark of Concorde Microsystems, Inc.
   
    The routines contained within this file are:

            main


*/

#define HIST_SINO_ROUTINES

/*   Include header for "support". Note that ALL globals and 
    structures are defined in this header file. */
#include "hist.h"
//#include "float.h"


/* output_sinogram

      This subroutine outputs the sinogram data. 

*/

int output_sinogram(pHist_Data phist_data, pData_Info psino_info)
{
    int i, j, k, l, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size, out_sino_size;
    int nSegs;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, del_off;
    int tot_crys, study_inter_cnt;
    int local_events[2];
    
    int num_sinos, tot_sinos, tot_sino_size;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, rtn_cnt;
    int lmin, lmax;
    
    int *crys_hist=NULL, *ltmp_ptr=NULL, *ltmp_ptr0=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *sino=NULL, *off_wind=NULL, *cur_sino=NULL, *cur_off_wind=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    int *tmp_scat=NULL, *tmp_scat_dels=NULL;
    
    float pl_src[MAXPROJS], axial_geo[MAX_PLANES];
    float rtmp, stmp, savg, scnts, gating_factor, decay_factor, frmin, frmax;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    float *axial_prompt=NULL, *axial_delay=NULL, *axial_delay_prompt=NULL;

    
    double del_t;
    time_t t0, t1;
    
    char str0[STRLEN], ErrBuf[STRLEN];
    char *ErrStr;
    
    int64_t itmp64;
    
    FILE *fptr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    
    
    /* Get "start" time */
    time(&t0);
   
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &psino_info->main_hdr;
    psub_hdr = &psino_info->sub_hdr;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
    /* Check for remapping */
    if (_remap) out_sino_size = _remap_sino_size;
    else out_sino_size = sino_size;
    //fprintf(stdout, "Nprojs: %d  nangs: %d   sino_size: %d.\n", 
    //        nprojs, nangs, sino_size);
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    
    /* Set local pointers to pointers inside the histogram data 
       structure. This simplies the conversion of this code */
    /* Pointers for Z elements information */
    z_elems = phist_data->z_elems;     /* Number of Z elements per segment */
    del_z = phist_data->del_z;         /* Total of Z elements UP TO segment */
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
    raw_singles_samples = phist_data->raw_singles_samples; /* Number of 'raw" singles samples */
    raw_singles = phist_data->raw_singles;         /* Total "raw" singles per block */
    deadtime_delays = phist_data->deadtime_delays;  /* Deadtime delays */
    /* Pointers for actual histogramming arrays */
    sino = phist_data->sino;        /* Integer histogram (sinograms) */
    off_wind = phist_data->off_wind; /* Integer "off window" sinogram for TX scatter */
    fsino = phist_data->fsino;       /* Float sinograms */
    blank = phist_data->blank;       /* Float blank sinogram */
    attn = phist_data->attn;        /* Float attenuation correction */
    /* Pointers for correction of delay/prompt ratios */
      /* Axial prompt histogram */
    axial_prompt = phist_data->axial_prompt;
      /* Axial delay histogram */
    axial_delay = phist_data->axial_delay;
      /* Axial delay/prompt ratio */
    axial_delay_prompt = phist_data->axial_delay_prompt;
    
    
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
    if (!_limited_memory) {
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
    
    /* DFN 03/03/04  Added support for eliminating "short" dynamic frames at end of scan */
    if (_dynflg == DYNAMIC_TIME) { 
      if (_use_gating) {
        rtmp = (float) _cur_time;
      } else {
        rtmp = (float) _hist_time;
      }
      /* Skip output if less than %75 of frame time AND not the first frame */
      if ((rtmp < (0.75 * (float) _dyn_inc)) && (_frame_count != 0)) {
        sprintf(ErrBuf, "Frame time less than requested dynamic frame time. Sinogram not written.                               \r");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        return(SUCCESS);
      }
    }
    /* Check for dynamic framing by "counts" */
    if (_dynflg == DYNAMIC_COUNTS) {
      /* Skip output if less than %75 of frame counts AND not the first frame */
      if (((float) _true_counter < (0.75 * (float) _dyn_inc)) && (_frame_count != 0)) {
        sprintf(ErrBuf, "Frame count less than requested dynamic frame count. Sinogram not written.                             \r");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        return(SUCCESS);
      } 
    }
    
    /* Get pointer to starting sino and off window (if present) */
    cur_sino = sino;
    cur_off_wind = off_wind;
    /* Output the histogram */
    sprintf(ErrBuf, "Writing histogram %5d at time %8.1f secs.                                           \r", 
                     _frame_count, ((float) _elapsed_time / _time_ticks));
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Set subheader to current values */
    /* Data file pointer */
    Update_Data_Pointer(psino_info);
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
      if ((_hist_time > 0) && (_acq_mode != ACQ_COIN)) {
        gating_factor = ((float) _cur_time / (float) _hist_time);
      } else {
        gating_factor = 1.0F;
      }
    }
    //sprintf(ErrBuf, "  cur_time: %10d    hist_time: %10d    gate_time: %10d    gating_factor: %8.4f.    \r", 
    //                 _cur_time, _hist_time, _gate_hist_time, gating_factor);
    //if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    //fprintf(stdout, "%s\n", ErrBuf);
    /* Store "current" absolute bed position */
    psub_hdr->bed_offset = _horiz_bed_pos;
    psub_hdr->end_bed_offset = _horiz_bed_pos;      /* Static bed position */
    psub_hdr->vertical_bed_offset = _vert_bed_pos;
    /* Store prompts, delays, and trues counters */
    if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
      psub_hdr->prompts = _prompt_counter - (_scatter_counter / 2);
      psub_hdr->delays = _delay_counter - (_scatter_delay_counter / 2);
      psub_hdr->trues = psub_hdr->prompts - psub_hdr->delays;
    } else {
      psub_hdr->prompts = _prompt_counter;
      psub_hdr->delays = _delay_counter;
      //psub_hdr->trues = _true_counter;
      psub_hdr->trues = _prompt_counter - _delay_counter;
    }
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
    /* DFN 11/12/04  Added support for output of separate prompt/delays rate by channel */
    if (_debug & DEBUG_CC_COUNTERS) {
      if (_local) {
          strcpy(str0, "debug_CC_counters.txt");
      } else {
          strcpy(str0, _base_output_filename);
          strcat(str0, "_CC_counters.txt");
      }
      /* Open the file by just doing a write with "at+" */
      fptr = fopen(str0, "at+");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening debug CC counters file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);
      }
      sprintf(ErrBuf, "Writing debug CC counters.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      fprintf(fptr, " %d  Prompt rates:", _frame_count);
      for (i = 0; i < NUM_RATE_COUNTERS; i++) {
        /* If time > 1/25 sec, compute current "average" rate */
        if (_hist_time > 40L) {
          itmp64 = (int64_t) _hist_time / (int64_t) 40L;
          itmp64 = _channel_prompt_counts_total[i] / itmp64;
        } else {
          itmp64 = _channel_prompt_counts_total[i];
        }
        /* "Count" is per 1/25 sec - make it per sec */
        itmp = (int) itmp64 * 25L;
        fprintf(fptr, "  %d", itmp);
      }
      fprintf(fptr, "    Delay rates:");
      for (i = 0; i < NUM_RATE_COUNTERS; i++) {
        /* If time > 1/25 sec, compute current "average" rate */
        if (_hist_time > 40L) {
          itmp64 = (int64_t) _hist_time / (int64_t) 40L;
          itmp64 = _channel_delay_counts_total[i] / itmp64;
        } else {
          itmp64 = _channel_delay_counts_total[i];
        }
        /* "Count" is per 1/25 sec - make it per sec */
        itmp = (int) itmp64 * 25L;
        fprintf(fptr, "  %d", itmp);
      }
      fprintf(fptr, "\n");
      fclose(fptr);
    }
    /* Check and calculate decay factor */       
    if (_lambda != 0.0) {
      /* Ooops...
      decay_factor = exp(_lambda * (((float) _frame_count + 0.5) * 
                         ((float) _dyn_inc / _time_ticks)));
      */
      /* This is the "time average" approach...
      decay_factor = exp(_lambda * (psub_hdr->frame_start + 
                         (psub_hdr->frame_duration / 2.0)));
      */
      /* This is the "counts average" approach, but it's "wrong" */
      /* decay_factor = exp(_lambda * psub_hdr->frame_start) * 
                     (exp(_lambda * psub_hdr->frame_duration) - 1.0) / 
                     (_lambda * psub_hdr->frame_duration); */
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
      psub_hdr->scale_factor = decay_factor * 
                               _plist_info->sub_hdr.scale_factor;
    } else {
      decay_factor = 1.0F;
      psub_hdr->decay_correction = 1.0F;
      psub_hdr->scale_factor = _plist_info->sub_hdr.scale_factor;
    }
    // DFN 05/03/04 Adjust scale factor by "gating" bins for "calibration"
    psub_hdr->scale_factor *= (gating_factor / _randoms_scale_factor);
    // DFN 08/26/04 Adjust scale factor if a "dwell" corrected dataset
    if (_acq_mode != ACQ_COIN) {
      psub_hdr->scale_factor = (psub_hdr->scale_factor / DWELL_FACTOR);
      //if (_avg_dwell_time > 0.0F) {
      //  psub_hdr->scale_factor *= ((float) _cur_time / _avg_dwell_time);
      //}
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
          /* Get the average singles rate based on # of samples */
          singles[i] = singles[i] / (float) singles_samples[i];
          /* Store it away and reset the count */
          psub_hdr->singles[i] = singles[i];
          singles_samples[i] = 1;
        } else {
          psub_hdr->singles[i] = 0.0;
          singles_samples[i] = 0;
        }
        /* Do the "raw" singles as well */
        if (raw_singles_samples[i] > 0) {
          /* Get the average singles rate based on # of samples */
          raw_singles[i] = raw_singles[i] / (float) raw_singles_samples[i];
          /* Store it away and reset the count */
          psub_hdr->raw_singles[i] = raw_singles[i];
          raw_singles_samples[i] = 1;
        } else {
          psub_hdr->raw_singles[i] = 0.0;
          raw_singles_samples[i] = 0;
        }
      }
      /* Check for singles acquisition and run through TX block singles array */
      if (_acq_mode == ACQ_SINGLES) {
        itmp = _num_trans_blks * _num_axial_blks * _crys_per_ring * _axial_crys;
        for (i = 0; i < itmp; i++) {
          if (phist_data->tx_singles_samples[i] > 0) {
            phist_data->tx_singles[i] = (phist_data->tx_singles[i] / 
                                         (float) phist_data->tx_singles_samples[i]);
            phist_data->tx_singles_samples[i] = 1;
          }
        }
        /* Output it to a file */
        strcpy(str0, _base_output_filename);
        strcat(str0, "_tx_singles.dat");
        /* Open the file by just doing a write with "wt+" */
        fptr = fopen(str0, "wb");     /* Open the file */
        if (fptr == NULL) {                   /* A "real" problem now */
          sprintf(ErrBuf, "Error opening TX block singles file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE); 
        }
        sprintf(ErrBuf, "Writing TX block singles - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        ftmp_ptr = phist_data->tx_singles;
        rtn_cnt = fwrite((char *) ftmp_ptr, sizeof(float), itmp, fptr);
        if (rtn_cnt != itmp) {
          sprintf(ErrBuf, "Error writing TX block singles file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          fclose(fptr);
          return(FAILURE);
        }
        fclose(fptr);
      }
      /* Check for deadtime correction - singles SHOULD be available */
      /* Check for global estimate */
      if ((_deadtime_type == GlobalSinglesEst) && (_acq_mode != ACQ_SINGLES)) {
        /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
        /* Compute deadtime correction using non-paralyzable model */
        psub_hdr->deadtime_correction = Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
        //fprintf(stdout, " Deadtime: %f.\n", psub_hdr->deadtime_correction);
        /* Deadtime correction should always be >= 1.0F */
        if (psub_hdr->deadtime_correction < 1.0F) psub_hdr->deadtime_correction = 1.0F;
        /* Put deadtime correction into scale factor */
        psub_hdr->scale_factor *= psub_hdr->deadtime_correction;
      }
      /* Check for "running" average global estimate */
      if ((_deadtime_type == RUNNING_DEADTIME) && (_acq_mode != ACQ_SINGLES)) {
        /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
        /* Compute deadtime correction using non-paralyzable model */
        //psub_hdr->deadtime_correction = Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
        /* DFN 07/07/04  Deadtime correction averaged over "instantenous" values */
        if (phist_data->deadtime_samples > 0) {
          rtmp = phist_data->deadtime / (float) phist_data->deadtime_samples;
          psub_hdr->deadtime_correction = Calc_Global_Deadtime_From_Avg(pmain_hdr, psub_hdr, rtmp);
        } else {
          psub_hdr->deadtime_correction = 1.0F;
        }
        //fprintf(stdout, " Deadtime total: %f   samples: %d   rtmp: %f   deadtime: %f.\n", 
        //                phist_data->deadtime, phist_data->deadtime_samples, 
        //                rtmp, psub_hdr->deadtime_correction);
        /* Deadtime correction should always be >= 1.0F */
        if (psub_hdr->deadtime_correction < 1.0F) psub_hdr->deadtime_correction = 1.0F;
        /* Put deadtime correction into scale factor */
        psub_hdr->scale_factor *= psub_hdr->deadtime_correction;
      }
    } else {
      /* Set number of singles rates in array to "0" */
      pmain_hdr->number_of_singles = 0;
      psub_hdr->number_of_singles = 0;
    }
    // DFN 07/26/04 Output file for debugging generation of randoms
    if (_debug & DEBUG_GEN_RANDOMS) {
      /* Setup drive and directory */
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, "debug_randoms.txt");
      /* Open the file by just doing a write with "wt+" */
      fptr = fopen(str0, "at+");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening debug randoms file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing debug randoms data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      
      fprintf(fptr, " %g\n", psub_hdr->frame_duration);
      fprintf(fptr, " %I64d\n", psub_hdr->raw_delays);
      for (i = 0; i < _tot_blks; i++) {
        fprintf(fptr, " %g\n", psub_hdr->raw_singles[i]);
      }
      
      fclose(fptr);
    }
    
    /* Calculate the "correction" for the delay/prompt ratios */
    /* Clear axial geometric profile and count */
    for (i = 0; i < nprojs; i++) {
      axial_geo[i] = 0.0F;
      //pl_cnt[i] = 0.0F;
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
    
    /* Output prompt/delay axial  components, if needed */
    if (_debug & DEBUG_COMP_NORM) {
      /* Setup drive and directory */
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, "debug_emission_delay_prompt_axial.dat");
      /* Open the file by just doing a write with "wb" */
      fptr = fopen(str0, "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening debug emission delay/prompt axial file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing debug emission delay/prompt axial data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      rtn_cnt = fwrite((char *) axial_delay_prompt, sizeof(float), 
                       _tot_Z, fptr);
      if (rtn_cnt != _tot_Z) {
        sprintf(ErrBuf, "Error writing debug emission delay_prompt axial file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        fclose(fptr);
        return(FAILURE);
      }
      fclose(fptr);
    }
    
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      /* Check for singles and CMS deadtime correction */
      if (_singles_present && (_deadtime_type == SinglesEst) && (_acq_mode != ACQ_SINGLES)) {
        Errflg = create_CMS_deadtime(phist_data);
        if (Errflg) {
          sprintf(ErrBuf, "\nError in creating estimated delays.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        /* Get temporary pointer to deadtime estimated delays */
        dead_ptr = deadtime_delays;
        /* Clear average deadtime */
        savg = 0.0;
      }
      lmin = MAX_POS_INT32;                 /* Minimum value in frame */
      lmax = MAX_NEG_INT32;                 /* Maximum value in frame */
      frmin = LARGEF;                       /* Minimum value in frame */
      frmax = NLARGEF;                      /* Maximum value in frame */
      // DFN 08/13/04  Added support for smoothing of singles via "big" block approach
      if ((_acq_mode == ACQ_SINGLES) && (_nAxes == 1) && (_debug & DEBUG_BIG_BLOCK)) {
        /* Essentially NO least significant bit ("half" the number of crystals) */
        /*   The "alternating" is every other bin, every other plane */
        /* Fill the "even" planes up first */
        for (j = 0; j < _tot_Z; j += 2) {
          /* Get pointer to prompts sinogram */
          tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * 
                          sino_size];
          for (k = 0; k < nangs; k += 2) {
            /* Get 2 "rows" */
            for (l = 0; l < nprojs; l++) {
              tmp_ptr[(k * nprojs) + l] += tmp_ptr[((k + 1) * nprojs) + l];
            }
            /* Interpolate "missing" ones */
            for (l = 1; l < (nprojs - 1); l += 2) {
              tmp_ptr[(k * nprojs) + l] = (tmp_ptr[(k * nprojs) + (l - 1)] + tmp_ptr[(k * nprojs) + (l + 1)]) / 2;
            }
            /*   and the "end" one */
            tmp_ptr[(k * nprojs) + (nprojs - 1)] = tmp_ptr[(k * nprojs) + (nprojs - 2)];
          }
          /* Interpolate the "intermediate" rows */
          for (k = 1; k < (nangs - 1); k += 2) {
            for (l = 0; l < nprojs; l++) {
              tmp_ptr[(k * nprojs) + l] = (tmp_ptr[((k - 1) * nprojs) + l] + tmp_ptr[((k + 1) * nprojs) + l]) / 2;
            }
          }
          /*   and the "end" angle */
          k = (nangs - 1);
          for (l = 1; l < nprojs; l++) {
            tmp_ptr[(k * nprojs) + l] = (tmp_ptr[((k - 1) * nprojs) + l] + tmp_ptr[nprojs - l]) / 2;
          }
          /*     and the "first" projection */
          tmp_ptr[(k * nprojs)] = (tmp_ptr[((k - 1) * nprojs)] + tmp_ptr[(k * nprojs) + 1]) / 2;
        }
        /* "Shift" planes to account for "combining" */
        for (j = 0; j < (_tot_Z - 1); j += 2) {
          /* Get pointer to prompts sinogram */
          tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * sino_size];
          icopy(tmp_ptr, &tmp_ptr[sino_size], sino_size);
        }
        /* Extrapolate the "first" plane */
        /* Get pointer to prompts sinogram */
        tmp_ptr = &sino[(((i * num_sinos) * _tot_Z)) * sino_size];
        for (k = 0; k < sino_size; k++) {
          rtmp = (float) tmp_ptr[k] - (((float) tmp_ptr[(2 * sino_size) + k] - tmp_ptr[k]) / 2.0F);
          tmp_ptr[k] = (int) rtmp;
        }
        /* Extrapolate the "last" plane */
        /* Get pointer to prompts sinogram */
        tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + (_tot_Z - 4)) * sino_size];
        for (k = 0; k < sino_size; k++) {
          rtmp = (float) tmp_ptr[(2 * sino_size) + k] + 
                         (((float) tmp_ptr[(2 * sino_size) + k] - tmp_ptr[k]) / 2.0F);
          tmp_ptr[(3 * sino_size) + k] = (int) rtmp;
        }
        /* Interpolate the remaining "odd" planes */
        for (j = 1; j < (_tot_Z - 2); j += 2) {
          /* Get pointer to prompts sinogram */
          tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * sino_size];
          for (k = 0; k < sino_size; k++) {
            tmp_ptr[sino_size + k] = (tmp_ptr[k] + tmp_ptr[(2 * sino_size) + k]) / 2;
          }
        }
      }
      for (j = 0; j < _tot_Z; j++) {
        /* Check for acq mode */
        if (_acq_mode != ACQ_COIN) {
          /* Get pointer to prompts sinogram */
          tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * 
                          sino_size];
          /* Scale the sinogram by the "dwell factor" */
          /*
          for (k = 0; k < nangs; k++) {
            for (l = 0; l < nprojs; l++) {
              *tmp_ptr = (*tmp_ptr / (int) DWELL_FACTOR);
              tmp_ptr++;
            }
          }
          */
        }
        /* Get pointer to prompts sinogram */
        tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * 
                        sino_size];
        /* Get pointer to delays sinogram, if needed */
        if ((_acq_mode != ACQ_SINGLES) && !_limited_memory) tmp_dels = &tmp_ptr[delay_offset];
        /* Calculate the geometric profiles */
        for (k = 0; k < nangs; k++) {
          /* Get pointers to geometric profiles */
          ltmp_ptr = geom_profile;
          if ((_acq_mode != ACQ_SINGLES) && !_limited_memory) ltmp_ptr0 = &geom_profile[nprojs];
          for (l = 0; l < nprojs; l++) {
            *ltmp_ptr += (int) *tmp_ptr;
            ltmp_ptr++;
            tmp_ptr++;
            if ((_acq_mode != ACQ_SINGLES) && !_limited_memory) {
              *ltmp_ptr0 += (int) *tmp_dels;
              ltmp_ptr0++;
              tmp_dels++;
            }
          }
        }
        /* Check for scatter correction of windowed TX */
        if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
          /* Get pointer to prompts sinogram */
          tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * 
                          sino_size];
          /* Get pointer to delays sinogram */
          tmp_dels = &tmp_ptr[delay_offset];
          /* Get pointer to scatter prompts sinogram */
          tmp_scat = &off_wind[(((i * num_sinos) * _tot_Z) + j) * 
                          sino_size];
          /* Get pointer to delays sinogram */
          tmp_scat_dels = &tmp_scat[delay_offset];
          /* Check for delays subtraction */
          if ((_delays_usage == SUBTRACT_DELAYS) && !_limited_memory) {
            for (k = 0; k < sino_size; k++) {
              /* Get "TRUES": prompts - delays - (scatter_prompts - scatter_delays) */
              itmp = (*tmp_scat - *tmp_scat_dels) / 2;
              *tmp_ptr -= (*tmp_dels + itmp);
              tmp_ptr++;
              tmp_dels++;
              tmp_scat++;
              tmp_scat_dels++;
            }
          } else {
            for (k = 0; k < sino_size; k++) {
              /* Get "prompts": prompts - scatter_prompts */
              *tmp_ptr -= (*tmp_scat / 2);
              tmp_ptr++;
              tmp_scat++;
            }
          }
        } else {        /* and everybody else... */
          /* Check for delays subtraction */
          if ((_delays_usage == SUBTRACT_DELAYS) && !_limited_memory) {
            /* Get pointer to prompts sinogram */
            tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * 
                            sino_size];
            /* Get pointer to delays sinogram */
            tmp_dels = &tmp_ptr[delay_offset];
            for (k = 0; k < sino_size; k++) {
              /* Get "TRUES": prompts - delays */
              *tmp_ptr -= *tmp_dels;
              tmp_ptr++;
              tmp_dels++;
            }
          }
        }
        /* Check for singles and CMS deadtime correction */
        if (_singles_present && (_deadtime_type == SinglesEst) && (_acq_mode != ACQ_SINGLES)) {
          /* Get pointer to prompts sinogram */
          tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * 
                          sino_size];
          /* Get pointer to delays sinogram */
          tmp_dels = &tmp_ptr[delay_offset];
          for (k = 0; k < sino_size; k++) {
            /* Compute LOR deadtime correction factor */
            if (*tmp_dels > 0) 
              stmp = (float) *dead_ptr / (float) *tmp_dels; 
            else stmp = 1.0;
            /* Correction factor should NEVER be < 1.0,
               i.e. corrects for potential round-off error. */
            if (stmp < 1.0) stmp = 1.0;
            /* Add to average */
            savg += stmp;
            /* Apply deadtime correction factor and store */
            rtmp = (float) *tmp_ptr * stmp;
            *tmp_ptr = (int) rtmp;
            /* Check for correcting delays */
            if (_delays_usage == SEPARATE_DELAYS) {
              rtmp = (float) *tmp_dels * stmp;
              *tmp_dels = (int) rtmp;
            }
            /* Increment all pointers */
            dead_ptr++;
            tmp_ptr++;
            tmp_dels++;
          }
        }
        /* Get pointer to current prompt sinogram */
        tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * 
                           sino_size];
        /* Check for remapping */
        if (_remap) {
          remap_sinogram((char *) tmp_ptr, PROC_INT);
          ftmp_ptr = _remap_fsino;
          /* Check for min and max in this plane */
          for (k = 0; k < out_sino_size; k++) {
            if (ftmp_ptr[k] < frmin) frmin = ftmp_ptr[k];     /* Minimum? */
            if (ftmp_ptr[k] > frmax) frmax = ftmp_ptr[k];     /* Maximum? */
          }
          //if (_verbose) fprintf(stdout, "Writing histogram.\n");
          /* Output each prompt sinogram */
          ErrStr = Data_Write(psino_info, (char *) ftmp_ptr, 
                              PROC_FLOAT, (unsigned int) out_sino_size);
        } else {
          /* Check for min and max in this plane */
          for (k = 0; k < out_sino_size; k++) {
            if (tmp_ptr[k] < lmin) lmin = tmp_ptr[k];     /* Minimum? */
            if (tmp_ptr[k] > lmax) lmax = tmp_ptr[k];     /* Maximum? */
          }
          //if (_verbose) fprintf(stdout, "Writing histogram.\n");
          /* Output each prompt sinogram */
          ErrStr = Data_Write(psino_info, (char *) tmp_ptr, 
                              PROC_INT, (unsigned int) out_sino_size);
        }
        /* Check for errors */
        if (ErrStr != NULL) {
          sprintf(ErrBuf, "\n%s", ErrStr);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
      }
      /* Check for remapping */
      if (_remap) {
        psub_hdr->minimum = frmin / _randoms_scale_factor;            /* Minimum value in frame */
        psub_hdr->maximum = frmax / _randoms_scale_factor;            /* Maximum value in frame */
      } else {
        psub_hdr->minimum = (float) lmin / _randoms_scale_factor;     /* Minimum value in frame */
        psub_hdr->maximum = (float) lmax / _randoms_scale_factor;     /* Maximum value in frame */
      }
      // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
      /* "frame" done, so update "header" */
      ErrStr = Frame_End(psino_info, 
                         _frame_count, local_events[0], _output_gating_bin, _bed);
      if (ErrStr != NULL) {
        sprintf(ErrBuf, "\n%s", ErrStr);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);
      }
      
      // DFN 09/10/04 Added support for listmode gantry temperature sensors
      if (_temperatures_present) {
        /* Find the averages */
        itmp = 0;
        rtmp = 0.0F;
        if (_log_ptr != NULL) fprintf(_log_ptr, "\n");
        fprintf(stdout, "\n");
        for (j = 0; j < _temperature_sensors; j++) {
          if (phist_data->temperature_samples[j] > 0) {
            phist_data->temperatures[j] = (phist_data->temperatures[j] / 
                                (float) phist_data->temperature_samples[j]);
            phist_data->temperature_samples[j] = 1;
            /* Output each one, if needed */
            if (_verbose) {
              sprintf(ErrBuf, "  Gantry sensor %d with average temperature %f (Celsius).", 
                              j, phist_data->temperatures[j]);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stdout, "%s\n", ErrBuf);
            }
            rtmp += phist_data->temperatures[j];
            itmp++;
          }
        }
        /* Output the "average" temperature */
        if (itmp > 0) {
          rtmp = (rtmp / (float) itmp);
          sprintf(ErrBuf, "   Average gantry temperature %f (Celsius) from %d sensors.", 
                          rtmp, itmp);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        }
      }
      
      /* Output average deadtime correction */
      if (_verbose && _singles_present && (_deadtime_type == SinglesEst) && 
          (_acq_mode != ACQ_SINGLES)) {
        /* Compute average deadtime correction factor */
        savg = (savg / (float) tot_sino_size);
        sprintf(ErrBuf, "\nAverage singles-based deadtime correction: %f.", savg);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
      }
      
      /* Check for output of geometric profile */
      if (_geom_ptr) {
        /* Check for delays subtraction */
        if ((_delays_usage == SUBTRACT_DELAYS) && !_limited_memory) {
          /* Get pointer to prompts profile */
          ltmp_ptr = geom_profile;
          /* Get pointer to delays profile */
          ltmp_ptr0 = &geom_profile[nprojs];
          for (k = 0; k < nprojs; k++) {
            /* Get "TRUES": prompts - delays */
            *ltmp_ptr -= *ltmp_ptr0;
            ltmp_ptr++;
            ltmp_ptr0++;
          }
        }
        /* Calculate the center-of-mass for the geometric profile */
        rtmp = icenter_of_mass((int *) geom_profile, 0, nprojs);
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, "Center of mass for geometric profile: %f.\n", rtmp);
          fprintf(_log_ptr, "Writing geometric profile data.\n");
        }
        fprintf(stdout, "Center of mass for geometric profile: %f.\n", rtmp);
        fprintf(stdout, "Writing geometric profile data.\n");
        rtn_cnt = fwrite((char *) geom_profile, sizeof(int), 
                         nprojs, _geom_ptr);
        if (rtn_cnt != nprojs) {
          sprintf(ErrBuf, "Error writing geometric profile file.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        for (k = 0; k <= (nprojs / 2); k++) {
          rtmp = _radius * _radius;
          rtmp = rtmp / (_ptsrc_radius * _ptsrc_radius);
          rtmp *= (((float) sin(_PI * (float) k / (float) _crys_per_ring)) * 
                   ((float) sin(_PI * (float) k / (float) _crys_per_ring)));
          if (rtmp < 1.0F) {
            rtmp = (float) sqrt(1.0F - rtmp); 
          } else {
            rtmp = 0.0F; 
          }
          if (k != (nprojs / 2)) pl_src[(nprojs / 2) + k] = rtmp;
          if (k != 0) pl_src[(nprojs / 2) - k] = rtmp;
        }
        rtn_cnt = fwrite((char *) &pl_src[0], sizeof(float), nprojs, _geom_ptr);
        if (rtn_cnt != nprojs) {
          sprintf(ErrBuf, "Error writing geometric profile file.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
      }
        
      /* Check for output of delays sinogram */
      if ((_delays_usage == SEPARATE_DELAYS) || (_delays_usage == SEPARATE_GENERATED_DELAYS)) {
        lmin = MAX_POS_INT32;                      /* Minimum value in frame */
        lmax = MAX_NEG_INT32;                      /* Maximum value in frame */
        frmin = LARGEF;                       /* Minimum value in frame */
        frmax = NLARGEF;                      /* Maximum value in frame */
        for (j = 0; j < _tot_Z; j++) {
          /* Get pointer to delays sinogram */
          tmp_ptr = &sino[((((i * num_sinos) + 1) * _tot_Z) + j) * 
                             sino_size];
          /* Check for scatter correction of windowed TX */
          if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
            /* Get pointer to scatter delays sinogram */
            tmp_scat_dels = &off_wind[((((i * num_sinos) + 1) * _tot_Z) + j) * 
                                      sino_size];
            for (k = 0; k < sino_size; k++) {
              /* Correct the scatter */
              *tmp_ptr -= (*tmp_scat_dels / 2);
              /* Increment pointers */
              tmp_scat_dels++;
              tmp_ptr++;
            }
          }
          /* Get pointer to delays sinogram */
          tmp_ptr = &sino[((((i * num_sinos) + 1) * _tot_Z) + j) * 
                             sino_size];
          /* Check for remapping */
          if (_remap) {
            remap_sinogram((char *) tmp_ptr, PROC_INT);
            ftmp_ptr = _remap_fsino;
            /* Check for min and max in this plane */
            for (k = 0; k < out_sino_size; k++) {
              if (ftmp_ptr[k] < frmin) frmin = ftmp_ptr[k];     /* Minimum? */
              if (ftmp_ptr[k] > frmax) frmax = ftmp_ptr[k];     /* Maximum? */
            }
            /* Output each delays sinogram */
            ErrStr = Data_Write(psino_info, (char *) ftmp_ptr, 
                                PROC_FLOAT, (unsigned int) out_sino_size);
          } else {
            /* Check for min and max in this plane */
            for (k = 0; k < out_sino_size; k++) {
              if (tmp_ptr[k] < lmin) lmin = tmp_ptr[k];     /* Minimum? */
              if (tmp_ptr[k] > lmax) lmax = tmp_ptr[k];     /* Maximum? */
            }
            /* Output each delays sinogram */
            ErrStr = Data_Write(psino_info, (char *) tmp_ptr, 
                                PROC_INT, (unsigned int) out_sino_size);
          }
          /* Check for errors */      
          if (ErrStr != NULL) {
            sprintf(ErrBuf, "\n%s", ErrStr);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
        }
        /* Check for remapping */
        if (_remap) {
          psub_hdr->minimum = frmin / _randoms_scale_factor;          /* Minimum value in frame */
          psub_hdr->maximum = frmax / _randoms_scale_factor;          /* Maximum value in frame */
        } else {
          psub_hdr->minimum = (float) lmin / _randoms_scale_factor;   /* Minimum value in frame */
          psub_hdr->maximum = (float) lmax / _randoms_scale_factor;   /* Maximum value in frame */
        }
        // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
        /* "frame" done, so update "header" */
        ErrStr = Frame_End(psino_info, 
                           _frame_count, local_events[1], _output_gating_bin, _bed);
        if (ErrStr != NULL) {
          sprintf(ErrBuf, "\n%s", ErrStr);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        /* Check for output of geometric profile */
        if (_geom_ptr) {
          /* Get pointer to delays profile */
          ltmp_ptr0 = &geom_profile[nprojs];
          //fprintf(stdout, "Writing geometric profile data.\n");
          rtn_cnt = fwrite((char *) ltmp_ptr0, sizeof(int), 
                           nprojs, _geom_ptr);
          if (rtn_cnt != nprojs) {
            sprintf(ErrBuf, "Error writing geometric profile file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
   
        }
      
      }
      /* Zero the geometric profile histogram array */
      ltmp_ptr = geom_profile;
      for (j = 0; j < (num_sinos * nprojs); j++) {
        *ltmp_ptr++ = 0;                  /* Clear it */
      }
    }
    /* Check for dynamic frames */
    if (_dynflg) {
      /* Get next dynamic frame increment */
      get_dynamic_incs(&_frame_incs);
    }
    _frame_count++;                   /* Increment frame count */

    /* Get time for writing histogram */
    time(&t1);
    del_t = difftime(t1, t0);
    //fprintf(stdout, " Histogram writing time: %f secs.\n", del_t);
    
    return(SUCCESS);
}


/* output_cbm_sinograms

      This subroutine outputs continuous bed motion sinograms as 
     they are produced. Also, when a "new frame" occurs, the full sinogram is output.

*/

int output_cbm_sinograms(pHist_Data phist_data, pData_Info psino_info)
{
    int i, j, k, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size, out_sino_size;
    int nSegs, plane_out, cbm_plane;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2;
    int tot_crys, study_inter_cnt;
    int local_events[2];
    
    int num_sinos, tot_sinos, tot_sino_size, sino_ptr;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, rtn_cnt;
    int ltmp;
    
    int *crys_hist=NULL, *ltmp_ptr=NULL, *ltmp_ptr0=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *cbm_plane_start=NULL, *cbm_plane_offset=NULL, *cbm_output_planes=NULL;
    int *cbm_plane_LORs=NULL, *cbm_total_LORs=NULL, *cbm_step_count=NULL;
    int *sino=NULL, *off_wind=NULL, *cur_sino=NULL, *cur_off_wind=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    int *tmp_scat=NULL, *tmp_scat_dels=NULL;
    
    float pl_src[MAXPROJS];
    float rtmp, pl_avg_cnt, decay_factor, plane_duration, gating_factor;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    float *cbm_in_sino=NULL, *cbm_out_sino=NULL;
    
    double del_t;
    time_t t0, t1;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &psino_info->main_hdr;
    psub_hdr = &psino_info->sub_hdr;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
    /* Check for remapping */
    if (_remap) out_sino_size = _remap_sino_size;
    else out_sino_size = sino_size;
    //fprintf(stdout, "Nprojs: %d  nangs: %d   sino_size: %d.\n", 
    //        nprojs, nangs, sino_size);
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    
    /* Set local pointers to pointers inside the histogram data 
       structure. This simplies the conversion of this code */
    /* Pointers for Z elements information */
    z_elems = phist_data->z_elems;     /* Number of Z elements per segment */
    del_z = phist_data->del_z;         /* Total of Z elements UP TO segment */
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
    raw_singles_samples = phist_data->raw_singles_samples; /* Number of 'raw" singles samples */
    raw_singles = phist_data->raw_singles;         /* Total "raw" singles per block */
    deadtime_delays = phist_data->deadtime_delays;  /* Deadtime delays */
    /* Pointer for continuous bed motion information */
    cbm_plane_start = phist_data->cbm_plane_start;      /* Start times for cont. bed motion planes */
          /* Current plane offset in sinograms for cont. bed motion */
    cbm_plane_offset = phist_data->cbm_plane_offset;
          /* Number of LORs per plane */
    cbm_plane_LORs = phist_data->cbm_plane_LORs;
          /* Total of LORs for each sampled plane */
    cbm_total_LORs = phist_data->cbm_total_LORs;
          /* Number of steps for each sampled plane */
    cbm_step_count = phist_data->cbm_step_count;
          /* Planes that have been written to disk during CBM */
    cbm_output_planes = phist_data->cbm_output_planes;
    cbm_in_sino = phist_data->cbm_in_sino;              /* Input sinogram for cont. bed motion */
    cbm_out_sino = phist_data->cbm_out_sino;            /* Output sinogram for cont. bed motion */
    /* Pointers for actual histogramming arrays */
    sino = phist_data->sino;        /* Integer histogram (sinograms) */
    off_wind = phist_data->off_wind; /* Integer "off window" sinogram for TX scatter */
    fsino = phist_data->fsino;       /* Float sinograms */
    blank = phist_data->blank;       /* Float blank sinogram */
    attn = phist_data->attn;        /* Float attenuation correction */
    
    /* Check for first pass on continuous bed motion output */
    //if (_horiz_cbm_plane == 0) {
      /* Calculate additional "planes" due to cont. bed motion */
      //itmp = _horiz_cbm_plane_steps - 1;
      itmp = _horiz_cbm_plane_steps;
      /* Number of Z dimension elements - "planes" */
      pmain_hdr->z_dim = _max_Z + itmp;
      /* Set number of "changing" elements per "axis" */
      pmain_hdr->delta_elements[0] = _max_Z + itmp;  /* Set it in header */ 
      if (_nAxes > 1) {                      /* Add in the planes/axis */
        for (i = 1; i < _nAxes; i++) {
          /* Get current number of "planes" for this axis and set it in header */
          pmain_hdr->delta_elements[i] = 2 * (z_elems[i] + itmp);
        }
      }
    //}
    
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
    if (!_limited_memory) {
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
    
    /* Get pointer to starting sino and off window (if present) */
    cur_sino = sino;
    cur_off_wind = off_wind;
    
    /* Clear min/max if first time through */
    if (_cur_horiz_bed_pass == 0) {
      psub_hdr->minimum = LARGEF;               /* Minimum value in frame */
      psub_hdr->maximum = NLARGEF;              /* Maximum value in frame */
    }
    
    /* Increment the step count for every plane */
    for (i = 0; i < _tot_Z; i++) {
      cbm_step_count[i]++;
    }
    /* Adjust the LOR counts for each plane */
    for (i = 0; i < _nAxes; i++) {
      for (j = 0; j < z_elems[i]; j++) {
        itmp = cbm_plane_offset[i] + j;
        if (itmp < 0) itmp += z_elems[i];
        if (itmp >= z_elems[i]) itmp -= z_elems[i];
        cbm_total_LORs[del_z[i] + itmp] += cbm_plane_LORs[del_z[i] + j];
        /* Do the same for the "negative" axis */
        if (i > 0) {
          cbm_total_LORs[del_z[i] + z_elems[i] + itmp] += cbm_plane_LORs[del_z[i] + z_elems[i] + j];
        }
      }
    }
    
    /* Is this the "end of frame" or a motion reversal? */
    if (_end_of_frame || _horiz_bed_reverse) {
      /* Bump number of passes during cont. bed motion */
      _horiz_cbm_passes++;
      /* Output the histogram */
      if (_end_of_frame) {
        sprintf(ErrBuf, "\nWriting continuous bed motion histograms frame %5d at time %8.1f secs.  \n", 
                         _frame_count, ((float) _elapsed_time / _time_ticks));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
      }
      /* Add current values to subheader values, if needed */
      /*   and time in "frame", both in secs */
      //psub_hdr->frame_duration = (float) _cur_time / _time_ticks;
      // DFN 07/29/04 Corrected factor for gating time, yet again
      // DFN 07/19/04 Corrected factor for gating time
      //psub_hdr->frame_duration = (float) _hist_time / _time_ticks;
      // DFN 06/11/03 Added correct support for gating time
      psub_hdr->frame_duration += (float) _cur_time / _time_ticks;
      if (_use_gating) {
        if (_gate_hist_time > 0) gating_factor = (float) _cur_time / (float) _gate_hist_time;
        else gating_factor = 1.0F;
      } else {  
        // DFN 07/29/04 Adjust factor for "true" histogramming time
        if ((_hist_time > 0) && (_acq_mode != ACQ_COIN)) {
          gating_factor = ((float) _cur_time / (float) _hist_time);
        } else {
          gating_factor = 1.0F;
        }
      } 
      // DFN 06/11/03 Added correct support for gating time
      /*
      if (_use_gating) {
        psub_hdr->frame_duration += ((float) _cur_time / _time_ticks);
      } else {
        psub_hdr->frame_duration += ((float) _hist_time / _time_ticks);
      }
      */
      /* Store "current" absolute bed position and cont. bed motion ending position */
      /*
      if (_cbm_dyn_flg && (_cur_horiz_bed_pass % 2)) {
        psub_hdr->bed_offset = _horiz_bed_start;
        psub_hdr->end_bed_offset = _horiz_bed_end;
      } else {
        psub_hdr->bed_offset = _horiz_bed_end;
        psub_hdr->end_bed_offset = _horiz_bed_start;
      }
      */
      if (_cbm_dyn_flg && (_frame_count % 2)) {
        psub_hdr->bed_offset = _horiz_bed_end;
        psub_hdr->end_bed_offset = _horiz_bed_start;
      } else {
        psub_hdr->bed_offset = _horiz_bed_start;
        psub_hdr->end_bed_offset = _horiz_bed_end;
      }
      /* Set number of current passes */
      psub_hdr->bed_passes = _horiz_cbm_passes;
      psub_hdr->vertical_bed_offset = _vert_bed_pos;
      /* Store prompts, delays, and trues counters */
      if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
        psub_hdr->prompts += (_prompt_counter - (_scatter_counter / 2));
        psub_hdr->delays += (_delay_counter - (_scatter_delay_counter / 2));
        psub_hdr->trues += (psub_hdr->prompts - psub_hdr->delays);
      } else {
        psub_hdr->prompts += _prompt_counter;
        psub_hdr->delays += _delay_counter;
        psub_hdr->trues += _true_counter;
      }
      /* DFN 05/14/03 Added support for unhistogrammed and "raw" events */
      psub_hdr->unhist_prompts += _unhist_prompt_counter;
      psub_hdr->unhist_delays += _unhist_delay_counter;
      psub_hdr->unhist_trues += _unhist_true_counter;
      psub_hdr->raw_prompts += _prompt_counts_total;
      psub_hdr->raw_delays += _delay_counts_total;
      psub_hdr->raw_trues += (_prompt_counts_total - _delay_counts_total);
      /* Check for true "end-of-frame" */
      if (_end_of_frame) {
        /* Frame start time (start of study = 0) */
        psub_hdr->frame_start = (float) _horiz_cbm_frame_time / _time_ticks;
        /* Compute prompts and delays rates */
        rtmp = (float) psub_hdr->raw_prompts / psub_hdr->frame_duration;
        psub_hdr->prompts_rate = (int) rtmp;
        rtmp = (float) psub_hdr->raw_delays / psub_hdr->frame_duration;
        psub_hdr->delays_rate = (int) rtmp;
        /* Subheader decay factor is ALWAYS "1.0" for cont. bed motion - taken care of in planes */
        psub_hdr->decay_correction = 1.0F;
        psub_hdr->scale_factor = _plist_info->sub_hdr.scale_factor;
        /* "Correct" scale factor to account for the "full" frame duration for each plane */
        psub_hdr->scale_factor *= psub_hdr->frame_duration;
        // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration"
        psub_hdr->scale_factor *= (gating_factor / _randoms_scale_factor);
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
              /* Get the average singles rate based on # of samples */
              singles[i] = singles[i] / (float) singles_samples[i];
              /* Store it away and reset the count */
              psub_hdr->singles[i] = singles[i];
              singles_samples[i] = 1;
            } else {
              psub_hdr->singles[i] = 0.0;
              singles_samples[i] = 0;
            }
            /* Do the "raw" singles as well */
            if (raw_singles_samples[i] > 0) {
              /* Get the average singles rate based on # of samples */
              raw_singles[i] = raw_singles[i] / (float) raw_singles_samples[i];
              /* Store it away and reset the count */
              psub_hdr->raw_singles[i] = raw_singles[i];
              raw_singles_samples[i] = 1;
            } else {
              psub_hdr->raw_singles[i] = 0.0;
              raw_singles_samples[i] = 0;
            }
          }
          /* Check for deadtime correction - singles SHOULD be available */
          /* Check for global estimate */
          if ((_deadtime_type == GlobalSinglesEst) && (_acq_mode != ACQ_SINGLES)) {
            /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
            /* Compute deadtime correction using non-paralyzable model */
            psub_hdr->deadtime_correction = Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
            /* Deadtime correction should always be >= 1.0F */
            if (psub_hdr->deadtime_correction < 1.0F) psub_hdr->deadtime_correction = 1.0F;
            /* Put deadtime correction into scale factor */
            psub_hdr->scale_factor *= psub_hdr->deadtime_correction;
          }
          /* Check for "running" average global estimate */
          if ((_deadtime_type == RUNNING_DEADTIME) && (_acq_mode != ACQ_SINGLES)) {
            /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
            /* Compute deadtime correction using non-paralyzable model */
            //psub_hdr->deadtime_correction = Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
            /* DFN 07/07/04  Deadtime correction averaged over "instantenous" values */
            if (phist_data->deadtime_samples > 0) {
              rtmp = phist_data->deadtime / (float) phist_data->deadtime_samples;
              psub_hdr->deadtime_correction = Calc_Global_Deadtime_From_Avg(pmain_hdr, psub_hdr, rtmp);
            } else {
              psub_hdr->deadtime_correction = 1.0F;
            }
            fprintf(stdout, "\n Deadtime: %f.\n", psub_hdr->deadtime_correction);
            /* Deadtime correction should always be >= 1.0F */
            if (psub_hdr->deadtime_correction < 1.0F) psub_hdr->deadtime_correction = 1.0F;
            /* Put deadtime correction into scale factor */
            psub_hdr->scale_factor *= psub_hdr->deadtime_correction;
          }
        } else {
          /* Set number of singles rates in array to "0" */
          pmain_hdr->number_of_singles = 0;
          psub_hdr->number_of_singles = 0;
        }
      }
      /* It's the "end of frame" or a motion reversal, so output the appropriate sinograms */
      for (i = 0; i < _nAxes; i++) {
        /* Do each plane in the axis */
        for (j = 0; j < z_elems[i]; j++) {
          /* Check for bed motion reversal, i.e. "dynamic" */
          if (_horiz_bed_reverse) {
            /* Get plane offset into sinogram, NOTE: it's the "previous" (i.e. "opposite") direction */
            if (_horiz_cbm_initial_direction == HORIZ_CBM_IN) {
              if (_horiz_cbm_direction == HORIZ_CBM_OUT) {                  /* WAS GOING IN... */
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane + j;
              } else if (_horiz_cbm_direction == HORIZ_CBM_IN) {            /* WAS GOING OUT... */
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane + j;
              }
            } else if (_horiz_cbm_initial_direction == HORIZ_CBM_OUT) {
              if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane - z_elems[i] + j + 1;
              } else if (_horiz_cbm_direction == HORIZ_CBM_IN) {
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane - z_elems[i] + j + 1;
              }
            } else {
              if (_horiz_cbm_direction == HORIZ_CBM_IN) {
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane + j;
              } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane + j;
              }
            }
          } else {
            /* Get plane offset into sinogram */
            if (_horiz_cbm_initial_direction == HORIZ_CBM_IN) {
              if (_horiz_cbm_direction == HORIZ_CBM_IN) {               /* IS GOING IN... */
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane + j;
              } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {       /* IS GOING OUT... */
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane + j;
              }
            } else if (_horiz_cbm_initial_direction == HORIZ_CBM_OUT) {
              if (_horiz_cbm_direction == HORIZ_CBM_IN) {
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane - z_elems[i] + j + 1;
              } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane - z_elems[i] + j + 1;
              }
            } else {
              if (_horiz_cbm_direction == HORIZ_CBM_IN) {
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane + j;
              } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
                plane_out = cbm_plane_offset[i] + j;
                cbm_plane = _horiz_cbm_plane + j;
              }
            }
          }
          //plane_out = (cbm_plane_offset[i] + j);
          if (plane_out < 0) plane_out += z_elems[i];
          if (plane_out >= z_elems[i]) plane_out -= z_elems[i];
          itmp = z_elems[i] + _horiz_cbm_plane_steps - 1;
          if (cbm_plane < 0) cbm_plane = 0;
          if (cbm_plane >= itmp) cbm_plane = itmp;
          /* Check for segment 0 - "direct" planes and "verbose" */
          if (_verbose && (i == 0)) {
            sprintf(ErrBuf, "   Writing continuous bed motion plane %5d.\r", 
                             cbm_plane);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s", ErrBuf);
          }
          /* Get start of axis and offset to plane */
          sino_ptr = del_z[i] + plane_out;
          /* Generate decay correction and put in counts per sec (+/- SHOULD be the same) */
          plane_duration = (float) (_cur_time - cbm_plane_start[sino_ptr]) / _time_ticks;
          if (plane_duration <= 0.0F) plane_duration = 1.0;
          if (_lambda != 0.0F) {
            /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
            rtmp = _lambda * plane_duration;
            if (rtmp == 0.0F) {
              sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              return(FAILURE);
            }
            decay_factor = ((float) exp(_lambda * ((float) _horiz_cbm_frame_time / _time_ticks)) * rtmp) / 
                           (1.0F - (float) exp(-rtmp));
            
          } else {
            decay_factor = 1.0F;
          }
          /* Total correction factor to get counts per sec */
          rtmp = decay_factor / plane_duration;
          /* Check for errors */
          if ((cbm_total_LORs[sino_ptr] == 0) || (cbm_step_count[sino_ptr] == 0)) {
            sprintf(ErrBuf, "\nError in cmb_total_LORs (%d) or cbm_step_count (%d) at cbm plane %d (%d @ %d).", 
                             cbm_total_LORs[sino_ptr], cbm_step_count[sino_ptr], cbm_plane, j, plane_out);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
          /* Adjust correction by average number of LORs per step */
          rtmp = (rtmp / ((float) cbm_total_LORs[sino_ptr] / (float) cbm_step_count[sino_ptr]));
          //rtmp = (rtmp / (float) cbm_total_LORs[sino_ptr]);
          /*
            sprintf(ErrBuf, "   Writing continuous bed motion plane %5d with correction: %d  %d.\r", 
                             cbm_plane, cbm_total_LORs[sino_ptr], cbm_step_count[sino_ptr]);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s", ErrBuf);
          */
          /* Get final offset into sinogram array */
          sino_ptr *= sino_size;
          /* Check for previous pass */
          if (cbm_output_planes[(i * MAX_CBM_PLANES) + cbm_plane] > 0) {
            ErrStr = Read_Planes(psino_info, cbm_in_sino, i, cbm_plane, 1);
            if (ErrStr != NULL) {
              sprintf(ErrBuf, "\n%s", ErrStr);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              return(FAILURE);
            }
            /* Get scalar multiplier */
            pl_avg_cnt = (float) cbm_output_planes[(i * MAX_CBM_PLANES) + cbm_plane];
          } else {
            for (k = 0; k < sino_size; k++) {
              cbm_in_sino[k] = 0.0F;
            }
            /* Get scalar multiplier */
            pl_avg_cnt = 0.0F;
          }
          /* Check for delays subtraction */
          if ((_delays_usage == SUBTRACT_DELAYS) && !_limited_memory) {
            for (k = 0; k < sino_size; k++) {
              ltmp = sino[sino_ptr + k] - sino[sino_ptr + delay_offset + k];
              /* Check for geometric normalization */
              if (_cbm_geo_norm) {
                cbm_out_sino[k] = (rtmp * fsino[k] * (float) ltmp);
              } else {
                cbm_out_sino[k] = (rtmp * (float) ltmp);
              }
              /* Average with previous inputs */
              cbm_out_sino[k] = ((cbm_out_sino[k] + (pl_avg_cnt * cbm_in_sino[k])) / 
                                    (pl_avg_cnt + 1.0F));
              /* Check for min/max in sinogram */
              if (cbm_out_sino[k] < psub_hdr->minimum) psub_hdr->minimum = cbm_out_sino[k];
              if (cbm_out_sino[k] > psub_hdr->maximum) psub_hdr->maximum = cbm_out_sino[k];
              /* Clear sinograms */
              sino[sino_ptr + k] = 0L;
              sino[sino_ptr + delay_offset + k] = 0L;
            }
          } else {
            for (k = 0; k < sino_size; k++) {
              /* Check for geometric normalization */
              if (_cbm_geo_norm) {
                cbm_out_sino[k] = (rtmp * fsino[k] * (float) sino[sino_ptr + k]);
              } else {
                cbm_out_sino[k] = (rtmp * (float) sino[sino_ptr + k]);
              }
              /* Average with previous inputs */
              cbm_out_sino[k] = ((cbm_out_sino[k] + (pl_avg_cnt * cbm_in_sino[k])) / 
                                    (pl_avg_cnt + 1.0F));
              /* Check for min/max in sinogram */
              if (cbm_out_sino[k] < psub_hdr->minimum) psub_hdr->minimum = cbm_out_sino[k];
              if (cbm_out_sino[k] > psub_hdr->maximum) psub_hdr->maximum = cbm_out_sino[k];
              /* Clear sinogram */
              sino[sino_ptr + k] = 0L;
            }
          }
          ErrStr = Write_Planes(psino_info, cbm_out_sino, i, cbm_plane, 1);
          if (ErrStr != NULL) {
            sprintf(ErrBuf, "\n%s", ErrStr);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
          /* Check for negative axis */
          if (i > 0) {
            if (cbm_output_planes[(i * MAX_CBM_PLANES) + cbm_plane] > 0) {
              ErrStr = Read_Planes(psino_info, cbm_in_sino, -i, cbm_plane, 1);
              if (ErrStr != NULL) {
                sprintf(ErrBuf, "\n%s", ErrStr);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
                return(FAILURE);
              }
            } else {
              for (k = 0; k < sino_size; k++) {
                cbm_in_sino[k] = 0.0F;
              }
            }
            /* Get final offset into sinogram array for negative axis */
            sino_ptr += ((int) z_elems[i] * (int) sino_size);
            /* Check for delays subtraction */
            if ((_delays_usage == SUBTRACT_DELAYS) && !_limited_memory) {
              for (k = 0; k < sino_size; k++) {
                ltmp = sino[sino_ptr + k] - sino[sino_ptr + delay_offset + k];
                /* Check for geometric normalization */
                if (_cbm_geo_norm) {
                  cbm_out_sino[k] = (rtmp * fsino[k] * (float) ltmp);
                } else {
                  cbm_out_sino[k] = (rtmp * (float) ltmp);
                }
                /* Average with previous inputs */
                cbm_out_sino[k] = ((cbm_out_sino[k] + (pl_avg_cnt * cbm_in_sino[k])) / 
                                      (pl_avg_cnt + 1.0F));
                /* Check for min/max in sinogram */
                if (cbm_out_sino[k] < psub_hdr->minimum) psub_hdr->minimum = cbm_out_sino[k];
                if (cbm_out_sino[k] > psub_hdr->maximum) psub_hdr->maximum = cbm_out_sino[k];
                /* Clear sinograms */
                sino[sino_ptr + k] = 0L;
                sino[sino_ptr + delay_offset + k] = 0L;
              }
            } else {
              for (k = 0; k < sino_size; k++) {
                /* Check for geometric normalization */
                if (_cbm_geo_norm) {
                  cbm_out_sino[k] = (rtmp * fsino[k] * (float) sino[sino_ptr + k]);
                } else {
                  cbm_out_sino[k] = (rtmp * (float) sino[sino_ptr + k]);
                }
                /* Average with previous inputs */
                cbm_out_sino[k] = ((cbm_out_sino[k] + (pl_avg_cnt * cbm_in_sino[k])) / 
                                      (pl_avg_cnt + 1.0F));
                /* Check for min/max in sinogram */
                if (cbm_out_sino[k] < psub_hdr->minimum) psub_hdr->minimum = cbm_out_sino[k];
                if (cbm_out_sino[k] > psub_hdr->maximum) psub_hdr->maximum = cbm_out_sino[k];
                /* Clear sinogram */
                sino[sino_ptr + k] = 0L;
              }
            }
            ErrStr = Write_Planes(psino_info, cbm_out_sino, -i, cbm_plane, 1);
            if (ErrStr != NULL) {
              sprintf(ErrBuf, "\n%s", ErrStr);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              return(FAILURE);
            }
          }
          /* Increment average plane, if this is a motion reversal, NOT a end of frame */
          if (!_end_of_frame) {
            cbm_output_planes[(i * MAX_CBM_PLANES) + cbm_plane]++;
          }
        }
      }
      // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
      /* "frame" done, so update "header", BUT ONLY IF NOT A "REVERSAL" */
      if (_end_of_frame) {
        ErrStr = Frame_End(psino_info, 
                           _frame_count, local_events[0], _output_gating_bin, _bed);
        if (ErrStr != NULL) {
          sprintf(ErrBuf, "\n%s", ErrStr);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
      
        // DFN 09/10/04 Added support for listmode gantry temperature sensors
        if (_temperatures_present) {
          /* Find the averages */
          itmp = 0;
          rtmp = 0.0F;
          if (_log_ptr != NULL) fprintf(_log_ptr, "\n");
          fprintf(stdout, "\n");
          for (j = 0; j < _temperature_sensors; j++) {
            if (phist_data->temperature_samples[j] > 0) {
              phist_data->temperatures[j] = (phist_data->temperatures[j] / 
                                  (float) phist_data->temperature_samples[j]);
              phist_data->temperature_samples[j] = 1;
              /* Output each one, if needed */
              if (_verbose) {
                sprintf(ErrBuf, "  Gantry sensor %d with average temperature %f (Celsius).", 
                                j, phist_data->temperatures[j]);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stdout, "%s\n", ErrBuf);
              }
              rtmp += phist_data->temperatures[j];
              itmp++;
            }
          }
          /* Output the "average" temperature */
          if (itmp > 0) {
            rtmp = (rtmp / (float) itmp);
            sprintf(ErrBuf, "   Average gantry temperature %f (Celsius) from %d sensors.", 
                            rtmp, itmp);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s\n", ErrBuf);
          }
        }
      
        /* Check for output of geometric profile */
        if (_geom_ptr) {
          /* Check for delays subtraction */
          if ((_delays_usage == SUBTRACT_DELAYS) && !_limited_memory) {
            /* Get pointer to prompts profile */
            ltmp_ptr = geom_profile;
            /* Get pointer to delays profile */
            ltmp_ptr0 = &geom_profile[nprojs];
            for (k = 0; k < nprojs; k++) {
              /* Get "TRUES": prompts - delays */
              *ltmp_ptr -= *ltmp_ptr0;
              ltmp_ptr++;
              ltmp_ptr0++;
            }
          }
          /* Calculate the center-of-mass for the geometric profile */
          rtmp = icenter_of_mass((int *) geom_profile, 0, nprojs);
          if (_log_ptr != NULL) {
            fprintf(_log_ptr, "Center of mass for geometric profile: %f.\n", rtmp);
            fprintf(_log_ptr, "Writing geometric profile data.\n");
          }
          fprintf(stdout, "Center of mass for geometric profile: %f.\n", rtmp);
          fprintf(stdout, "Writing geometric profile data.\n");
          rtn_cnt = fwrite((char *) geom_profile, sizeof(int), 
                           nprojs, _geom_ptr);
          if (rtn_cnt != nprojs) {
            sprintf(ErrBuf, "Error writing geometric profile file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
          for (k = 0; k <= (nprojs / 2); k++) {
            rtmp = _radius * _radius;
            rtmp = rtmp / (_ptsrc_radius * _ptsrc_radius);
            rtmp *= (((float) sin(_PI * (float) k / (float) _crys_per_ring)) * 
                     ((float) sin(_PI * (float) k / (float) _crys_per_ring)));
            if (rtmp < 1.0F) {
              rtmp = (float) sqrt(1.0F - rtmp); 
            } else {
              rtmp = 0.0F; 
            }
            if (k != (nprojs / 2)) pl_src[(nprojs / 2) + k] = rtmp;
            if (k != 0) pl_src[(nprojs / 2) - k] = rtmp;
          }
          rtn_cnt = fwrite((char *) &pl_src[0], sizeof(float), nprojs, _geom_ptr);
          if (rtn_cnt != nprojs) {
            sprintf(ErrBuf, "Error writing geometric profile file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
        }
        /* Check for output of geometric profile */
        if (_geom_ptr && (_delays_usage == SEPARATE_DELAYS)) {
          /* Get pointer to delays profile */
          ltmp_ptr0 = &geom_profile[nprojs];
          //fprintf(stdout, "Writing geometric profile data.\n");
          rtn_cnt = fwrite((char *) ltmp_ptr0, sizeof(int), 
                           nprojs, _geom_ptr);
          if (rtn_cnt != nprojs) {
            sprintf(ErrBuf, "Error writing geometric profile file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
        }
      
      
        /* Zero the geometric profile histogram array */
        ltmp_ptr = geom_profile;
        for (j = 0; j < (num_sinos * nprojs); j++) {
          *ltmp_ptr++ = 0;                  /* Clear it */
        }
      
        /* Output information */
        if (_verbose) {
          sprintf(ErrBuf, "\nCompleted writing continuous bed motion histograms frame %5d at time %8.1f secs.  \n", 
                           _frame_count, ((float) _elapsed_time / _time_ticks));
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
        }
        /* Clear number of passes during cont. bed motion */
        _horiz_cbm_passes = 0;
        /* Clear subheader parameters for a possible next "dynamic" */
        Reset_Sub_Hdr(psub_hdr);
        _frame_count++;                   /* Increment frame count */
      }
      
      /* "Reset" pointers for end-of-frame */
      /*
      if (_horiz_cbm_direction == HORIZ_CBM_IN) {
        _horiz_cbm_plane = 0;
      } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
        _horiz_cbm_plane = _max_Z + _horiz_cbm_plane_steps - 1;
      } */
      /* Clear LOR and steps */
      for (i = 0; i < _tot_Z; i++) {
        cbm_total_LORs[i] = 0;          /* "Clear" total of LORs for each sampled plane */
        /* "Clear" number of steps for each sampled plane */
        cbm_step_count[i] = 0;
      }
      for (i = 0; i < _nAxes; i++) {
        cbm_plane_offset[i] = 0;            /* "Clear" plane offsets */
      }
    } else {                        /* Output the single plane histograms */
      /* Get plane offset into sinogram */
      if (_horiz_cbm_initial_direction == HORIZ_CBM_IN) {
        if (_horiz_cbm_direction == HORIZ_CBM_IN) {
          cbm_plane = _horiz_cbm_plane;
        } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
          cbm_plane = _horiz_cbm_plane + z_elems[0] - 1;
        }
      } else if (_horiz_cbm_initial_direction == HORIZ_CBM_OUT) {
        if (_horiz_cbm_direction == HORIZ_CBM_IN) {
          cbm_plane = _horiz_cbm_plane;
        } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
          cbm_plane = _horiz_cbm_plane + z_elems[0] - 1;
        }
      } else {
        if (_horiz_cbm_direction == HORIZ_CBM_IN) {
          cbm_plane = _horiz_cbm_plane;
        } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
          cbm_plane = _horiz_cbm_plane + z_elems[0] - 1;
        }
      }
      itmp = z_elems[0] + _horiz_cbm_plane_steps - 1;
      if (cbm_plane < 0) cbm_plane = 0;
      if (cbm_plane >= itmp) cbm_plane = itmp;
      if (_verbose) {
        sprintf(ErrBuf, "Writing continuous bed motion plane %5d at time %8.1f secs.            \r", 
                         cbm_plane, ((float) _elapsed_time / _time_ticks));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s", ErrBuf);
      }
      /* Not the "end of frame", so just output the appropriate sinograms */
      for (i = 0; i < _nAxes; i++) {
        /* Get plane offset into sinogram */
        if (_horiz_cbm_initial_direction == HORIZ_CBM_IN) {
          if (_horiz_cbm_direction == HORIZ_CBM_IN) {
            plane_out = cbm_plane_offset[i];
            cbm_plane = _horiz_cbm_plane;
          } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
            plane_out = z_elems[i] + cbm_plane_offset[i] - 1;
            cbm_plane = _horiz_cbm_plane + z_elems[i] - 1;
          }
        } else if (_horiz_cbm_initial_direction == HORIZ_CBM_OUT) {
          if (_horiz_cbm_direction == HORIZ_CBM_IN) {
            plane_out = cbm_plane_offset[i];
            cbm_plane = _horiz_cbm_plane;
          } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
            plane_out = z_elems[i] + cbm_plane_offset[i] - 1;
            cbm_plane = _horiz_cbm_plane + z_elems[i] - 1;
          }
        } else {
          if (_horiz_cbm_direction == HORIZ_CBM_IN) {
            plane_out = cbm_plane_offset[i];
            cbm_plane = _horiz_cbm_plane;
          } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
            plane_out = z_elems[i] + cbm_plane_offset[i] - 1;
            cbm_plane = _horiz_cbm_plane + z_elems[i];
          }
        }
        if (plane_out < 0) plane_out += z_elems[i];
        if (plane_out >= z_elems[i]) plane_out -= z_elems[i];
        itmp = z_elems[i] + _horiz_cbm_plane_steps - 1;
        if (cbm_plane < 0) cbm_plane = 0;
        if (cbm_plane >= itmp) cbm_plane = itmp;
        /* Get start of axis and offset to plane */
        sino_ptr = del_z[i] + plane_out;
        /* Generate decay correction and put in counts per sec (+/- SHOULD be the same) */
        plane_duration = (float) (_cur_time - cbm_plane_start[sino_ptr]) / _time_ticks;
        /* Set plane start to current time */
        cbm_plane_start[sino_ptr] = _cur_time;
        if (plane_duration <= 0.0) plane_duration = 1.0;
        if (_lambda != 0.0) {
          /* This is the "counts average" approach, based on NEMA - DFN 06/06/02 */
          rtmp = _lambda * plane_duration;
          if (rtmp == 0.0F) {
            sprintf(ErrBuf, "\nError in calculating decay correction - zero frame duration.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
          decay_factor = ((float) exp(_lambda * ((float) _horiz_cbm_frame_time / _time_ticks)) * rtmp) / 
                         (1.0F - (float) exp(-rtmp));
          
        } else {
          decay_factor = 1.0F;
        }
        /* Total correction factor to get counts per sec */
        rtmp = decay_factor / plane_duration;
        /* Adjust correction by average number of LORs per step */
        rtmp = (rtmp / ((float) cbm_total_LORs[sino_ptr] / (float) cbm_step_count[sino_ptr]));
        //rtmp = (rtmp / (float) cbm_total_LORs[sino_ptr]);
        /*
            sprintf(ErrBuf, "   Writing continuous bed motion plane %5d with correction: %d  %d.\r", 
                             cbm_plane, cbm_total_LORs[sino_ptr], cbm_step_count[sino_ptr]);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s", ErrBuf);
        */
        /* Clear LORs and step count */
        cbm_total_LORs[sino_ptr] = 0;
        cbm_step_count[sino_ptr] = 0;
        /* Check for "negative" axis */
        if (i > 0) {
          /* Clear LORs and step count */
          cbm_total_LORs[z_elems[i] + sino_ptr] = 0;
          cbm_step_count[z_elems[i] + sino_ptr] = 0;
        }
        /* Get final offset into sinogram array */
        sino_ptr *= sino_size;
        /* Check for previous pass */
        if (cbm_output_planes[(i * MAX_CBM_PLANES) + cbm_plane] > 0) {
          ErrStr = Read_Planes(psino_info, cbm_in_sino, i, cbm_plane, 1);
          if (ErrStr != NULL) {
            sprintf(ErrBuf, "\n%s", ErrStr);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
          /* Get scalar multiplier */
          pl_avg_cnt = (float) cbm_output_planes[(i * MAX_CBM_PLANES) + cbm_plane];
        } else {
          for (j = 0; j < sino_size; j++) {
            cbm_in_sino[j] = 0.0F;
          }
          /* Get scalar multiplier */
          pl_avg_cnt = 0.0F;
        }
        /* Check for delays subtraction */
        if ((_delays_usage == SUBTRACT_DELAYS) && !_limited_memory) {
          for (j = 0; j < sino_size; j++) {
            ltmp = sino[sino_ptr + j] - sino[sino_ptr + delay_offset + j];
            /* Check for geometric normalization */
            if (_cbm_geo_norm) {
              cbm_out_sino[j] = (rtmp * fsino[j] * (float) ltmp);
            } else {
              cbm_out_sino[j] = (rtmp * (float) ltmp);
            }
            /* Average with previous inputs */
            cbm_out_sino[j] = ((cbm_out_sino[j] + (pl_avg_cnt * cbm_in_sino[j])) / 
                                  (pl_avg_cnt + 1.0F));
            /* Check for min/max in sinogram */
            if (cbm_out_sino[j] < psub_hdr->minimum) psub_hdr->minimum = cbm_out_sino[j];
            if (cbm_out_sino[j] > psub_hdr->maximum) psub_hdr->maximum = cbm_out_sino[j];
            /* Clear sinograms */
            sino[sino_ptr + j] = 0L;
            sino[sino_ptr + delay_offset + j] = 0L;
          }
        } else {
          for (j = 0; j < sino_size; j++) {
            /* Check for geometric normalization */
            if (_cbm_geo_norm) {
              cbm_out_sino[j] = (rtmp * fsino[j] * (float) sino[sino_ptr + j]);
            } else {
              cbm_out_sino[j] = (rtmp * (float) sino[sino_ptr + j]);
            }
            /* Average with previous inputs */
            cbm_out_sino[j] = ((cbm_out_sino[j] + (pl_avg_cnt * cbm_in_sino[j])) / 
                                  (pl_avg_cnt + 1.0F));
            /* Check for min/max in sinogram */
            if (cbm_out_sino[j] < psub_hdr->minimum) psub_hdr->minimum = cbm_out_sino[j];
            if (cbm_out_sino[j] > psub_hdr->maximum) psub_hdr->maximum = cbm_out_sino[j];
            /* Clear sinogram */
            sino[sino_ptr + j] = 0L;
          }
        }
        ErrStr = Write_Planes(psino_info, cbm_out_sino, i, cbm_plane, 1);
        if (ErrStr != NULL) {
          sprintf(ErrBuf, "\n%s", ErrStr);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        /* Check for negative axis */
        if (i > 0) {
          /* Check for previous pass */
          if (cbm_output_planes[(i * MAX_CBM_PLANES) + cbm_plane] > 0) {
            ErrStr = Read_Planes(psino_info, cbm_in_sino, -i, cbm_plane, 1);
            if (ErrStr != NULL) {
              sprintf(ErrBuf, "\n%s", ErrStr);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              return(FAILURE);
            }
          } else {
            for (j = 0; j < sino_size; j++) {
              cbm_in_sino[j] = 0.0F;
            }
          }
          /* Get final offset into sinogram array for negative axis */
          sino_ptr += ((int) z_elems[i] * (int) sino_size);
          /* Check for delays subtraction */
          if ((_delays_usage == SUBTRACT_DELAYS) && !_limited_memory) {
            for (j = 0; j < sino_size; j++) {
              ltmp = sino[sino_ptr + j] - sino[sino_ptr + delay_offset + j];
              /* Check for geometric normalization */
              if (_cbm_geo_norm) {
                cbm_out_sino[j] = (rtmp * fsino[j] * (float) ltmp);
              } else {
                cbm_out_sino[j] = (rtmp * (float) ltmp);
              }
              /* Average with previous inputs */
              cbm_out_sino[j] = ((cbm_out_sino[j] + (pl_avg_cnt * cbm_in_sino[j])) / 
                                    (pl_avg_cnt + 1.0F));
              /* Check for min/max in sinogram */
              if (cbm_out_sino[j] < psub_hdr->minimum) psub_hdr->minimum = cbm_out_sino[j];
              if (cbm_out_sino[j] > psub_hdr->maximum) psub_hdr->maximum = cbm_out_sino[j];
              /* Clear sinograms */
              sino[sino_ptr + j] = 0L;
              sino[sino_ptr + delay_offset + j] = 0L;
            }
          } else {
            for (j = 0; j < sino_size; j++) {
              /* Check for geometric normalization */
              if (_cbm_geo_norm) {
                cbm_out_sino[j] = (rtmp * fsino[j] * (float) sino[sino_ptr + j]);
              } else {
                cbm_out_sino[j] = (rtmp * (float) sino[sino_ptr + j]);
              }
              /* Average with previous inputs */
              cbm_out_sino[j] = ((cbm_out_sino[j] + (pl_avg_cnt * cbm_in_sino[j])) / 
                                    (pl_avg_cnt + 1.0F));
              /* Check for min/max in sinogram */
              if (cbm_out_sino[j] < psub_hdr->minimum) psub_hdr->minimum = cbm_out_sino[j];
              if (cbm_out_sino[j] > psub_hdr->maximum) psub_hdr->maximum = cbm_out_sino[j];
              /* Clear sinogram */
              sino[sino_ptr + j] = 0L;
            }
          }
          ErrStr = Write_Planes(psino_info, cbm_out_sino, -i, cbm_plane, 1);
          if (ErrStr != NULL) {
            sprintf(ErrBuf, "\n%s", ErrStr);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
        }
        /* Increment average plane count as having been output */
        cbm_output_planes[(i * MAX_CBM_PLANES) + cbm_plane]++;
      }
      /* Adjust steps, etc. for next output */
      _cur_horiz_cbm_step = _next_horiz_cbm_step;
      itmp = _max_Z + _horiz_cbm_plane_steps - 1;
      _horiz_cbm_plane += _horiz_cbm_direction;
      if (_horiz_cbm_plane < 0) _horiz_cbm_plane = 0;
      if (_horiz_cbm_plane >= itmp) _horiz_cbm_plane = itmp;
      /* Get the "next" step */
      if (_horiz_cbm_initial_direction == HORIZ_CBM_IN) {
        if (_horiz_cbm_direction == HORIZ_CBM_IN) {
          _next_horiz_cbm_step = _horiz_bed_start + 
                                 ((float) ((_horiz_cbm_plane + _horiz_cbm_direction)) * 
                                           _axial_plane_size);
        } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
          _next_horiz_cbm_step = _horiz_bed_start + 
                                 ((float) _horiz_cbm_plane * 
                                           _axial_plane_size);
        }
      } else if (_horiz_cbm_initial_direction == HORIZ_CBM_OUT) {
        if (_horiz_cbm_direction == HORIZ_CBM_IN) {
          _next_horiz_cbm_step = _horiz_bed_start + 
                                 ((float) ((_horiz_cbm_plane - _horiz_cbm_plane_steps)) * 
                                           _axial_plane_size);
        } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
          _next_horiz_cbm_step = _horiz_bed_start + 
                                 ((float) ((_horiz_cbm_plane - _horiz_cbm_plane_steps + 
                                            _horiz_cbm_direction)) * 
                                           _axial_plane_size);
        }
      } else {
        if (_horiz_cbm_direction == HORIZ_CBM_IN) {
          _next_horiz_cbm_step = _horiz_bed_start + 
                                 ((float) ((_horiz_cbm_plane + _horiz_cbm_direction)) * 
                                           _axial_plane_size);
        } else if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
          _next_horiz_cbm_step = _horiz_bed_start + 
                                 ((float) _horiz_cbm_plane * 
                                           _axial_plane_size);
        }
      }
      /* Check for "negative" positions */
      if (_next_horiz_cbm_step < 0.0F) _next_horiz_cbm_step = 0.0F;
      
      //_next_horiz_cbm_step = _horiz_bed_start + 
      //                       ((float) ((_horiz_cbm_plane + _horiz_cbm_direction)) * 
      //                                 _axial_plane_size);
      /*
      if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
        _next_horiz_cbm_step = _horiz_bed_start - 
                               ((float) (itmp - (_horiz_cbm_plane - 1)) * _axial_plane_size);
        _next_horiz_cbm_step = _horiz_bed_start - 
                               ((float) (itmp - (_horiz_cbm_plane - 1)) * _axial_plane_size);
      } else {
        _next_horiz_cbm_step = _horiz_bed_start + 
                               ((float) (_horiz_cbm_plane + 1) * _axial_plane_size);
      }
      */
      /* Adjust the plane offsets for each axis */
      for (j = 0; j < _nAxes; j++) {
        cbm_plane_offset[j] += _horiz_cbm_direction;
        if (cbm_plane_offset[j] < 0) cbm_plane_offset[j] = z_elems[j] - 1;
        if (cbm_plane_offset[j] >= z_elems[j]) cbm_plane_offset[j] = 0;
      }
    }
    
    /* Check for dynamic frames */
    if (_cbm_dyn_flg && _end_of_frame) {
      /* Get next dynamic frame increment */
      get_dynamic_incs(&_frame_incs);
      /* Clear number of passes in cont. bed motion dynamic */
      _cbm_dyn_passes = 0;
    }

    /* Get time for writing histogram */
    time(&t1);
    del_t = difftime(t1, t0);
    //fprintf(stdout, " Histogram writing time: %f secs.\n", del_t);
    
    return(SUCCESS);
}

/* remap_sinogram

     Subroutine which performs the "remapping" on the sinogram data pointed 
    to by "sino". The sinogram can be either "int" or "float" data. "data_type" 
    indicates which type of data it is. The remapping is done using bilinear 
    interpolation. The remapping data structures are assumed to have been 
    previously setup. Upon return, if the data type is "int", both 
    "_remap_sino" and "_remap_fsino" contain valid data.

*/

void remap_sinogram(char *sino, int data_type)
{

    int i, sino_size, iproj, iproj1, iangle, iangle_off, iangle1_off;
    int *ltmp_ptr;
    float rtmp, pr_frac0, pr_frac1, ang_frac0, ang_frac1, proj_val, *ftmp_ptr;

    
    if (((data_type != PROC_INT) && (data_type != PROC_FLOAT)) || (sino == NULL)) return;
    
    //if (_verbose) fprintf(stdout, "\nRemapping sinogram.\n");
    sino_size = _def_angles * _study_projs;
    ltmp_ptr = (int *) sino;
    ftmp_ptr = (float *) sino;
    /* Clear remap float sinogram */
    fzero(_remap_fsino, _remap_sino_size);
    for (i = 0; i < sino_size; i++) {
      if (data_type == PROC_INT) {
        rtmp = (float) *ltmp_ptr;
      } else {
        rtmp = *ftmp_ptr;
      }
      
      iproj = _proj_map[i];
      iangle = _angle_map[i];
      if ((iproj >= 0) && (iproj < _remap_projs) && (iangle >= 0)) {
        iproj1 = (iproj + 1);
        iangle = iangle % _remap_angles;
        iangle_off = iangle * _remap_projs;
        iangle1_off = ((iangle + 1) % _remap_angles) * _remap_projs;
        pr_frac0 = _proj_frac0[i];
        pr_frac1 = _proj_frac1[i];
        ang_frac0 = _angle_frac0[i];
        ang_frac1 = _angle_frac1[i];
      
        proj_val = rtmp * pr_frac0;
        _remap_fsino[iangle_off + iproj] += proj_val * ang_frac0;
        _remap_fsino[iangle1_off + iproj] += proj_val * ang_frac1;
        
        if (iproj1 < _remap_projs) {
          proj_val = rtmp * pr_frac1;
          _remap_fsino[iangle_off + iproj1] += proj_val * ang_frac0;
          _remap_fsino[iangle1_off + iproj1] += proj_val * ang_frac1;
        }
      }
      
      ltmp_ptr++;
      ftmp_ptr++;
    }
    /* Check for "int" remap sinogram */
    if (data_type == PROC_INT) {
      for (i = 0; i < _remap_sino_size; i++) {
        _remap_sino[i] = (int) _remap_fsino[i];
      }
    }
}


/* remap_frame

      This subroutine generates and outputs the remapped sinogram data 
     from an input sinogram data set. 

*/

int remap_frame(pHist_Data phist_data, pData_Info psino_info)
{
    int j, k, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size;
    int nSegs;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2;
    int tot_crys, study_inter_cnt;
    int local_events[2];
    
    int num_sinos, tot_sinos, tot_sino_size;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, rtn_cnt;
    
    int *crys_hist=NULL, *ltmp_ptr=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *sino=NULL, *cur_sino=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    
    float frmin, frmax;
    float *scatter_profile=NULL, *scatter=NULL;
    float *tx_sino=NULL, *blank=NULL;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL, *attn=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    
    double del_t;
    time_t t0, t1;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &psino_info->main_hdr;
    psub_hdr = &psino_info->sub_hdr;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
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
    scatter_profile = phist_data->scatter_profile;  /* Float scatter profile */
    scatter = phist_data->scatter;      /* Float scatter sinogram */
    
    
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
    if (!_limited_memory) {
      num_sinos = 2;                  /* "2" sino volumes */
      delay_offset = tot_sino_size;   /* Offset to delays sino volume */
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
    
    /* Get pointer to starting sino */
    cur_sino = sino;
     
    /* Remap the input sinogram and output the new sinogram. */ 
    
    /* Read "input" as "floats" */
    sprintf(ErrBuf, "Remapping frame %4d.    ", _frame_count);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Copy current input sinogram subheader to remap sinogram subheader */
    ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, psub_hdr);
    if (ErrStr != NULL) {
      sprintf(ErrBuf, "Error copying input sinogram subheader to remap sinogram subheader.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);
    }
    /* Data file pointer */
    Update_Data_Pointer(psino_info);
    /* Calculate the scale factor, apply to attn BEFORE checking for <1.0. 
         Stored scale factor is 1.0 */
    //psub_hdr->scale_factor = 1.0;
    /* Invert frame scale factor for application BEFORE inversion of attn values */
    //if (frscale != 0.0) frscale = (1.0 / frscale);
    /* Assumes that there is ONLY 1 frame */
    frmin = LARGEF;                      /* Minimum value in frame */
    frmax = NLARGEF;                     /* Maximum value in frame */
    for (j = 0; j < _tot_Z; j++) {
      //fprintf(stdout, "Generating plane %d atten.\n", j);
      /* First read the current sinogram */
      rtn_cnt = Data_Read(_plist_info, (char *) fsino, 
                          PROC_FLOAT, sino_size);
      if (rtn_cnt != sino_size) {     /* Check for errors */
        ErrStr = Data_Error(_plist_info);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        return(FAILURE);
      }
      /* Now remap the sinogram */
      remap_sinogram((char *) fsino, PROC_FLOAT);
      ftmp_ptr = _remap_fsino;
      /* Check for min and max in this plane */
      for (k = 0; k < _remap_sino_size; k++) {
        if (ftmp_ptr[k] < frmin) frmin = ftmp_ptr[k];     /* Minimum? */
        if (ftmp_ptr[k] > frmax) frmax = ftmp_ptr[k];     /* Maximum? */
      }
      /* Output each "float" remapped sinogram */
      ErrStr = Data_Write(psino_info, (char *) ftmp_ptr, 
                          PROC_FLOAT, (unsigned int) _remap_sino_size);
      if (ErrStr != NULL) {
        return(FAILURE);
      }
    }
    psub_hdr->minimum = frmin / _randoms_scale_factor;             /* Minimum value in frame */
    psub_hdr->maximum = frmax / _randoms_scale_factor;             /* Maximum value in frame */
    if (_verbose) fprintf(stdout, "Output frame header.\n");
    /* "frame" done, so update "header" */
    ErrStr = Frame_End(psino_info, 
                       _input_frame, _input_event, _input_gate, _input_bed);
    if (ErrStr != NULL) {
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
      fprintf(stderr, "%s\n", ErrStr);
      return(FAILURE);
    }

    _frame_count++;                   /* Increment frame count */
    
    /* Get time for writing remapped sinogram */
    time(&t1);
    del_t = difftime(t1, t0);
    //fprintf(stdout, " Sinogram remapping writing time: %f secs.\n", del_t);
    
    return(SUCCESS);
}


/* list_hist

      This subroutine does the actually histogramming based on 
    parameters setup within the main routine. Both SSRB and 
    full 3D histogramming are supported. 

*/

/* Aurelien - modified signature */

int list_hist(pHist_Data phist_data, int* selection_Boot_Coeff, int sub_Size, int N)
{
    int i, j, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size, nprojs2;
    int nSegs, ssrb_pl, del_off, del_axis;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, ax, ay, bx, by, headA, prompt;
    int r_theta, calc_proj, calc_theta, calc_ring_diff, calc_axis, calc_plane_offset;
    int tot_crys, study_inter_cnt, itmpA, itmpB;
    int skip_hist, local_events[2];
    
    int num_sinos, tot_sinos, sino_ptr, tot_sino_size;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, eff_tot;
    int cur_bucket, sino_offset_pl;
    
    int *crys_hist=NULL, *ltmp_ptr=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    int *plane_profile=NULL;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *cbm_plane_start=NULL, *cbm_plane_offset=NULL, *cbm_output_planes=NULL;
    int *sino=NULL, *off_wind=NULL, *cur_sino=NULL, *cur_off_wind=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    
    float src_ratio, rtmp;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    float *axial_prompt=NULL, *axial_delay=NULL, *axial_delay_prompt=NULL;

	/* Aurelien */
	int event_Counter;



    double del_t;
    time_t t0, t1, t2;
    
    int64_t next_coins;

    //event_word32 ew;
    static pEvent_Word64   ew_64;
    
    pList_Mode plist_mode = NULL;
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    
    char ErrBuf[STRLEN], str0[STRLEN], *ErrStr=NULL;
    
    FILE *fptr;
    
    /* Aurelien */
	event_Counter = 0;

    /* Check for rotating source acquisition, but NOT a "fixed" pt src */
    if ((_acq_mode != ACQ_COIN) && ((_output_mode != NormData) || (_norm_type != PLANE_NORM)) && 
        (_fixed_tx_ay < 0.0F)) {
      Errflg = get_dwell_time(phist_data);
      if (Errflg) return(Errflg);
      if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB)) return(Errflg);
      /* Make sure listmode file is at beginning */
      ErrStr = Reset_List_Mode(_plist_info);
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        Errflg = FAILURE;
        return(Errflg);
      }
    }

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &_pout_info->main_hdr;
    psub_hdr = &_pout_info->sub_hdr;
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
    // DFN 08/17/04 Clear TX source and bed parameters
    clear_TX();
    clear_horizontal_bed();
    clear_vertical_bed();
    

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
    sprintf(ErrBuf, "Nprojs: %d  nangs: %d   sino_size: %d.", 
            nprojs, nangs, sino_size);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    nprojs2 = nprojs / 2;                       /* Half of projections */
    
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
    /* Pointer for continuous bed motion information */
    cbm_plane_start = phist_data->cbm_plane_start;      /* Start times for cont. bed motion planes */
          /* Current plane offset in sinograms for cont. bed motion */
    cbm_plane_offset = phist_data->cbm_plane_offset;
          /* Planes that have been written to disk during CBM */
    cbm_output_planes = phist_data->cbm_output_planes;
    /* Pointers for actual histogramming arrays */
    sino = phist_data->sino;        /* Integer histogram (sinograms) */
    off_wind = phist_data->off_wind; /* Integer "off window" sinogram for TX scatter */
    fsino = phist_data->fsino;       /* Float sinograms */
    blank = phist_data->blank;       /* Float blank sinogram */
    attn = phist_data->attn;        /* Float attenuation correction */
    /* Pointers for correction of delay/prompt ratios */
      /* Axial prompt histogram */
    axial_prompt = phist_data->axial_prompt;
      /* Axial delay histogram */
    axial_delay = phist_data->axial_delay;
      /* Axial delay/prompt ratio */
    axial_delay_prompt = phist_data->axial_delay_prompt;
    
    // DFN 07/11/03 Added support for "axial" correction of src position 
    src_ratio = (_radius - _ptsrc_radius) / (_radius + _ptsrc_radius);
    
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
    
    /* Initialize our pointer arrays used to specify the sinograms */
    /* Do the BIG one first - the sinogram array */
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
    
    
    /* Allocate "plane_profile" buffer */
    plane_profile = (int *) malloc(_max_Z * sizeof(int));
    if (plane_profile == NULL) {
      sprintf(ErrBuf, "Error allocating plane_profile buffer.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);
    }
   
    /* Zero the geometric profile histogram array */
    ltmp_ptr = geom_profile;
    for (i = 0; i < (num_sinos * nprojs); i++) {
      *ltmp_ptr++ = 0;                  /* Clear it */
    }
    
    /* Zero the plane profile array */
    ltmp_ptr = plane_profile;
    for (i = 0; i < _max_Z; i++) {
      *ltmp_ptr++ = 0;                  /* Clear it */
    }
    
    /* Now start histogramming */
    /* Get pointer to starting sino and off window (if present) */
    cur_sino = sino;
    cur_off_wind = off_wind;
    
    /* Clear sinogram arrays, if gating AND not accumulating */
    if (_use_gating && !_gate_accumulate) {
      /* Zero the sinogram array */
      tmp_ptr = sino;
      for (i = 0; i < (tot_sinos * _tot_Z); i++) {
        for (j = 0; j < sino_size; j++) {
          *tmp_ptr++ = 0;                  /* Clear it */
        }
      }
      if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
        /* Zero the scatter sinogram array */
        tmp_ptr = cur_off_wind;
        for (i = 0; i < (tot_sinos * _tot_Z); i++) {
          for (j = 0; j < sino_size; j++) {
            *tmp_ptr++ = 0;                  /* Clear it */
          }
        }
      }
    }
    
    _tot_coins = 0;
    next_coins = 1000000L;
    eff_tot = 0;            /* Clear "bad" counts */
    sprintf(ErrBuf, "Starting histogramming.");
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Set listmode structure pointer for file */
    plist_mode = _plist_info->plist_mode;
    //while ((!get_event(_plist_info, phist_data)) && (_tevent_counter < 10000000L)) {
    while (!get_event(_plist_info, phist_data)) {
      skip_hist = DO_HIST;            /* Normally DO NOT skip histogramming */
      
      // DFN 04/23/03 Added support for gated, dynamic studies */
      if ((_pout_info != NULL) && 
          (_hist_on || 
           ((_end_of_frame || _new_gate || _new_horiz_cmb_step) && (_output_mode == SinoData)))) {
        /* Check for "end of frame" - dynamic or static */
        if (((_end_of_frame && !_use_gating) || 
             (_end_of_frame && _use_gating && _new_gate) || (_horiz_cbm_flg && _horiz_bed_reverse)) && 
            (_output_mode == SinoData)) {
          /* Check for cont. bed motion */
          if (_horiz_cbm_flg) {
            /* Output the histograms */
            Errflg = output_cbm_sinograms(phist_data, _pout_info);
            if (Errflg) return(FAILURE);
            /* Check for dynamic frames and "end of dynamics" */
            if (_cbm_dyn_flg && _end_of_frame) {
              if ((float) _remaining_cbm_passes < (0.75 * (float) _cbm_dyn_inc)) return(SUCCESS);
            }
            /* Reset current cont. bed plane start times */
            for (i = 0; i < _tot_Z; i++) {
              cbm_plane_start[i] = 0;
            }
            /* Check for true "end-of-frame" */
            if (_end_of_frame) {
              /* Reset cont. bed output planes */
              for (i = 0; i < (MAXAXES * MAX_CBM_PLANES); i++) {
                cbm_output_planes[i] = 0;             /* "Clear" output planes */
              }
              /* Set initial frame start time */
              _horiz_cbm_frame_time = _new_frame_time;
            }
            /* Clear bed motion reversal flag */
            _horiz_bed_reverse = FALSE;
          } else {
            // DFN 09/07/04  Added support for generating an estimate of the randoms, if needed
            if (_acq_mode != ACQ_SINGLES) {
              if (((_delay_counter == 0L) && (_delays_usage != NO_DELAYS)) || 
                  (_delays_usage == SEPARATE_GENERATED_DELAYS) || 
                  (_delays_usage == SUBTRACT_GENERATED_DELAYS)) {
                Errflg = generate_estimated_randoms(phist_data);
                if (Errflg) return(FAILURE);
              }
            }
            /* Output the histograms */
            Errflg = output_sinogram(phist_data, _pout_info);
            if (Errflg) return(FAILURE);
            if (_debug & DEBUG_DIRECT_EFF) {
              if (_eff_ptr != NULL) {
                sprintf(ErrBuf, "Writing crystal efficiency histogram.");
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stdout, "%s\n", ErrBuf);   
                for (i = 0; i < (num_sinos * _axial_crys); i++) {
                  /* Output each ring */
                  fwrite(&crys_hist[i * _crys_per_ring], sizeof(int), 
                         _crys_per_ring, _eff_ptr);
                  /* Clear efficiencies */
                  izero((int *) &crys_hist[i * _crys_per_ring], _crys_per_ring);
                }
              }
            }
          }
          /* Zero the sinogram array */
          tmp_ptr = sino;
          for (i = 0; i < (tot_sinos * _tot_Z); i++) {
            for (j = 0; j < sino_size; j++) {
              *tmp_ptr++ = 0;                  /* Clear it */
            }
          }
          if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
            /* Zero the scatter sinogram array */
            tmp_ptr = cur_off_wind;
            for (i = 0; i < (tot_sinos * _tot_Z); i++) {
              for (j = 0; j < sino_size; j++) {
                *tmp_ptr++ = 0;                  /* Clear it */
              }
            }
          }
   
          /* Zero the geometric profile histogram array */
          ltmp_ptr = geom_profile;
          for (i = 0; i < (num_sinos * nprojs); i++) {
            *ltmp_ptr++ = 0;                  /* Clear it */
          }
          
          /* Zero the plane profile array */
          ltmp_ptr = plane_profile;
          for (i = 0; i < _max_Z; i++) {
            *ltmp_ptr++ = 0;                  /* Clear it */
          }
          /* Clear axial ring histograms */
          for (i = 0; i < axial_pwr2_sq; i++) {
            axial_prompt[i] = 0.0F;
            axial_delay[i] = 0.0F;
            axial_delay_prompt[i] = 0.0F;
          }
          
          /* Setup frame times for dynamics */
          _prev_start = _frame_time;
          _prev_duration = _cur_time;
          _frame_time = _new_frame_time;    /* Get new frame start */
          _cur_time = 0;                    /*   clear current time */
          _hist_time = 0;                   /*   and histogramming time */
          _gate_hist_time = 0;              /*   and gating histogramming time */
          _optical_time = -101;             /*   previous optical switch time. */
          /* Clear prompts, delays, and trues counters */
          _prompt_counter = 0L;
          _delay_counter = 0L;
          _true_counter = 0L;   
          _unhist_prompt_counter = 0L;    /* Unhistogrammed prompt counter */   
          _unhist_delay_counter = 0L;     /* Unhistogrammed delay counter */   
          _unhist_true_counter = 0L;      /* Unhistogrammed true counter */
          _scatter_counter = 0L;
          _scatter_delay_counter = 0L;
          _end_of_frame = FALSE;            /* Clear "end of frame" */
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
          /* DFN 07/07/04 Running deadtime calculation */
          /* Set deadtime running average to current deadtime and a single sample */
          phist_data->deadtime = phist_data->current_deadtime;
          phist_data->deadtime_samples = 1;
          //fprintf(stdout, " Current deadtime: %f.\n", phist_data->deadtime);
        } else if (_horiz_cbm_flg && _new_horiz_cmb_step && (_output_mode == SinoData)) {
          /* Output the current cont. bed motion histograms */
          Errflg = output_cbm_sinograms(phist_data, _pout_info);
          if (Errflg) return(FAILURE);
          /* Reset current cont. bed plane start times, if motion reversal */
          if (_horiz_bed_reverse) {
            for (i = 0; i < _tot_Z; i++) {
              cbm_plane_start[i] = 0;
            }
          }
          _new_horiz_cmb_step = FALSE;     /* New cont. bed step */
          /* Clear bed motion reversal flag, just in case */
          _horiz_bed_reverse = FALSE;
        }
          //else if (_new_gate && (_output_mode == SinoData))  {
          // DFN 04/23/03 Ony a single gate at a time, no need to "reset"
          /* Set pointer to new gate */
          //cur_sino = &sino[_cur_gate_bin * num_sinos * tot_sino_size];
          //if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
          //  cur_off_wind = &off_wind[_cur_gate_bin * num_sinos * tot_sino_size];
          //}
          //_new_gate = FALSE;                /* Always clear "new gate" */
        //}
        _new_gate = FALSE;                /* Always clear "new gate" */
        if (_hist_on && _tx_hist_on) {
          /* Set pointer to current "packet" */
          ew_64 = &plist_mode->PRF_event_word;
          if (_acq_mode == ACQ_SINGLES) {
            /* Set prompt */
            prompt = 1;                     /* Always a "prompt" */
        
            /* Get A detector value from point source position */
            headA = _tx_head;                 /* Get head A value */
            /* Get transxial location of A detector */
            ax = _tx_ax;
            /* Get axial location of A detector */
            ay = _tx_ay;
        
            /* Get B detector value from event (use the "A" detector value) */
            bx = _ax_crys;
            by = _ay_crys;
            /*
            if (_singles_out_counter < SINGLES_OUT) {
              fprintf(stderr, "   Crystal X: %d  Y: %d.\n", 
                              bx, by);
              fprintf(stderr, "   PtSrc X: %d  Y: %d.\n", 
                              ax, ay);
            }
            */
          
            /* Check for point source correction */
            if (_ptsrc_corr_type) {
              /* Now get the "correct" point source position */
              ax = ptsrc_corr[_ptsrc_ax_offset + bx];
              // DFN 07/11/03 Added support for "axial" offset correction, but NOT for "fixed" pt src
              //if (((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType))) {
              if (((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) && 
                  (_fixed_tx_ay < 0.0F)) {
                rtmp = src_ratio * (_tx_ay_f - (float) by);     /* Get axial difference */
                rtmp = (_tx_ay_f - rtmp);
                /* Store "new" axial crystal value */
                ay = (int) rtmp;
              }
            }
            /* Get the "low" and "high" for "valid" singles */
            if (bx > ax) {
              itmp = bx - ax;
            } else {
              itmp = ax - bx;
            }
            /* Skip histogramming if not "valid" */
            if ((itmp < INVALID_SINGLES) || 
                (itmp > (_crys_per_ring - INVALID_SINGLES)) || 
                (ax < 0) || (ay < 0) || (ay >= _axial_crys)) {
              skip_hist = SKIP_HIST;
            }
            /* Get pointer to current bucket histogram */
            cur_bucket = ((ax + 
                          (_crys_per_ring / (2 * _num_trans_modules))) / 
                          (_crys_per_ring / _num_trans_modules));
            if (cur_bucket == _num_trans_modules) cur_bucket--;
            cur_bucket *= tot_crys;
          } else {
            /* Get prompt or delay */
            prompt = _current_event;
          
            /* Get A detector from event */
            ax = _ax_crys;
            ay = _ay_crys;
            // DFN 04/04/03 Reverse direction for test
            /*
            itmp = ax / 8;
            ax = 7 - (ax - (itmp * 8));
            ax += (itmp * 8);
            itmp = ay / 8;
            ay = 7 - (ay - (itmp * 8));
            ay += (itmp * 8);
            */
          
            /* Get B detector from event */
            bx = _bx_crys;
            by = _by_crys;
            // DFN 04/04/03 Reverse direction for test
            /*
            itmp = bx / 8;
            bx = 7 - (bx - (itmp * 8));
            bx += (itmp * 8);
            itmp = by / 8;
            by = 7 - (by - (itmp * 8));
            by += (itmp * 8);
            */
          
            /* Check for pt source TX coincidence to check for "valid" events */
            if (_acq_mode == ACQ_WINTXCOIN) {
              skip_hist = SKIP_HIST;             /* Set to skip unless "valid" */
              if (_tx_ax >= _crys_per_ring) {
                eff_tot++;                  /* Increment "bad" count */
                /*
                fprintf(stderr, "Exceeded # of crystals per ring: %d %d.\n",
                        _tx_ax, _crys_per_ring);
                
                return(FAILURE); */ 
              } else {
                if (_ptsrc_corr_type) {
                  itmp = ptsrc_corr[_ptsrc_ax_offset + bx];
                  // DFN 07/11/03 Added support for "axial" offset correction
                  if ((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) {
                    rtmp = src_ratio * (_tx_ay_f - (float) by);     /* Get axial difference */
                    rtmp = (_tx_ay_f - rtmp);
                    /* Store "new" axial crystal value */
                    ay = (int) rtmp;
                    if ((ay < 0) || (ay >= _axial_crys)) skip_hist = SKIP_HIST;
                  }
                } else {
                  itmp = _tx_ax;
                }
                /* Check the various "possibilities" */
                if (itmp >= 0) {
                  /* Check for a "true" */
                  itmpA = itmp - _del_valid_pts;
                  itmpB = (itmp + _del_valid_pts) % _crys_per_ring;
                  if (itmpA < 0)  {
                    itmpA += _crys_per_ring;
                    if ((ax >= itmpA) || (ax <= itmpB)) {
                      skip_hist = DO_HIST;          /* "Valid" event, so do it */ 
                    }
                  } else {
                    if ((ax >= itmpA) && (ax <= itmpB)) {
                      skip_hist = DO_HIST;          /* "Valid" event, so do it */ 
                    } 
                  }
                  /* Check for "off window", ie. "scatter" */
                  if ((skip_hist == SKIP_HIST) && _tx_scatter_correct) {
                    itmp = ((itmp + (2 * (_del_valid_pts + 1))) % _crys_per_ring);
                    itmpA = itmp - _del_valid_pts;
                    itmpB = (itmp + _del_valid_pts) % _crys_per_ring;
                    if (itmpA < 0)  {
                      itmpA += _crys_per_ring;
                      if ((ax >= itmpA) || (ax <= itmpB)) {
                        skip_hist = OFF_WINDOW_HIST;    /* "Valid" event, so do it */ 
                      }
                    } else {
                      if ((ax >= itmpA) && (ax <= itmpB)) {
                        skip_hist = OFF_WINDOW_HIST;    /* "Valid" event, so do it */ 
                      } 
                    }
                  }
                }
                /* Check for "off window", ie. "scatter" */
                if ((skip_hist == SKIP_HIST) && _tx_scatter_correct) {
                  if (_ptsrc_corr_type) {
                    itmp = ptsrc_corr[_ptsrc_ax_offset + bx];
                    // DFN 07/11/03 Added support for "axial" offset correction
                    if ((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) {
                      rtmp = src_ratio * (_tx_ay_f - (float) by);     /* Get axial difference */
                      rtmp = (_tx_ay_f - rtmp);
                      /* Store "new" axial crystal value */
                      ay = (int) rtmp;
                      if ((ay < 0) || (ay >= _axial_crys)) skip_hist = SKIP_HIST;
                    }
                  } else {
                    itmp = _tx_ax;
                  }
                  if (itmp >= 0) {
                    itmp = (itmp - (2 * (_del_valid_pts + 1)));
                    if (itmp < 0) itmp += _crys_per_ring;
                    itmpA = itmp - _del_valid_pts;
                    itmpB = (itmp + _del_valid_pts) % _crys_per_ring;
                    if (itmpA < 0)  {
                      itmpA += _crys_per_ring;
                      if ((ax >= itmpA) || (ax <= itmpB)) {
                        skip_hist = OFF_WINDOW_HIST;    /* "Valid" event, so do it */ 
                      }
                    } else {
                      if ((ax >= itmpA) && (ax <= itmpB)) {
                        skip_hist = OFF_WINDOW_HIST;    /* "Valid" event, so do it */ 
                      } 
                    }
                  }
                }
                if (skip_hist == SKIP_HIST) {
                  if (_ptsrc_corr_type) {
                    itmp = ptsrc_corr[_ptsrc_ax_offset + ax];
                    // DFN 07/11/03 Added support for "axial" offset correction
                    if ((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) {
                      rtmp = src_ratio * (_tx_ay_f - (float) by);     /* Get axial difference */
                      rtmp = (_tx_ay_f - rtmp);
                      /* Store "new" axial crystal value */
                      ay = (int) rtmp;
                      if ((ay < 0) || (ay >= _axial_crys)) skip_hist = SKIP_HIST;
                    }
                  } else {
                    itmp = _tx_ax;
                  }
                  if (itmp >= 0) {
                    /* Check for a "true" */
                    itmpA = itmp - _del_valid_pts;
                    itmpB = (itmp + _del_valid_pts) % _crys_per_ring;
                    if (itmpA < 0)  {
                      itmpA += _crys_per_ring;
                      if ((bx >= itmpA) || (bx <= itmpB)) {
                        skip_hist = DO_HIST;    /* "Valid" event, so do it */ 
                      }
                    } else {
                      if ((bx >= itmpA) && (bx <= itmpB)) {
                        skip_hist = DO_HIST;    /* "Valid" event, so do it */ 
                      } 
                    }
                    /* Check for "off window", ie. "scatter" */
                    if ((skip_hist == SKIP_HIST) && _tx_scatter_correct) {
                      itmp = ((itmp + (2 * (_del_valid_pts + 1))) % _crys_per_ring);
                      itmpA = itmp - _del_valid_pts;
                      itmpB = (itmp + _del_valid_pts) % _crys_per_ring;
                      if (itmpA < 0)  {
                        itmpA += _crys_per_ring;
                        if ((bx >= itmpA) || (bx <= itmpB)) {
                          skip_hist = OFF_WINDOW_HIST;  /* "Valid" event, so do it */ 
                        }
                      } else {
                        if ((bx >= itmpA) && (bx <= itmpB)) {
                          skip_hist = OFF_WINDOW_HIST;  /* "Valid" event, so do it */ 
                        } 
                      }
                    }   
                  }
                  /* Check for "off window", ie. "scatter" */
                  if ((skip_hist == SKIP_HIST) && _tx_scatter_correct) {
                    if (_ptsrc_corr_type) {
                      itmp = ptsrc_corr[_ptsrc_ax_offset + ax];
                      // DFN 07/11/03 Added support for "axial" offset correction
                      if ((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) {
                        rtmp = src_ratio * (_tx_ay_f - (float) by);     /* Get axial difference */
                        rtmp = (_tx_ay_f - rtmp);
                        /* Store "new" axial crystal value */
                        ay = (int) rtmp;
                        if ((ay < 0) || (ay >= _axial_crys)) skip_hist = SKIP_HIST;
                      }
                    } else {
                      itmp = _tx_ax;
                    }
                    if (itmp >= 0) {
                      itmp = (itmp - (2 * (_del_valid_pts + 1)));
                      if (itmp < 0) itmp += _crys_per_ring;
                      itmpA = itmp - _del_valid_pts;
                      itmpB = (itmp + _del_valid_pts) % _crys_per_ring;
                      if (itmpA < 0)  {
                        itmpA += _crys_per_ring;
                        if ((bx >= itmpA) || (bx <= itmpB)) {
                          skip_hist = OFF_WINDOW_HIST;      /* "Valid" event, so do it */ 
                        }
                      } else {
                        if ((bx >= itmpA) && (bx <= itmpB)) {
                          skip_hist = OFF_WINDOW_HIST;      /* "Valid" event, so do it */ 
                        } 
                      }   
                    }
                  }
                }
              }
            }
          }
            
          // DFN 07/21/03 Added support for pt src calibration
          if ((_acq_mode == ACQ_WINTXCOIN) || (_acq_mode == ACQ_TXCOIN) ||
              (_acq_mode == ACQ_SINGLES)) {
            if (_cal_pt_src) {
              if (((_tx_ax != _cal_tx_ax) && (_cal_tx_ax != -1)) || 
                  ((_tx_ay != _cal_tx_ay) && (_cal_tx_ay != -1))) {
                skip_hist = SKIP_HIST;
              }
            }
          }
        
          /* Check for pt src position debugging */
          if (_debug & DEBUG_PTSRC_HIST) {
            /* Check for current "valid" point source position */
            if (_tx_ax != _test_crys) skip_hist = SKIP_HIST;
          }
        
          /* DFN 04/23/03 Added support for processing gates one at a time */
          if (_use_gating) {
            if (_all_gates_found && (_cur_gating_bin != _output_gating_bin)) {
              skip_hist = SKIP_HIST;
            }
          }
            
          /* Do a "quick" check on the ring difference */
          itmp = ay - by;
          if ((itmp > _max_rd) || (-itmp > _max_rd)) skip_hist = SKIP_HIST;
        
          /* Skip histogramming if set */
          if (skip_hist != SKIP_HIST) {
            // DFN 08/13/04  Added support for smoothing of singles via "big" block approach
            if ((_acq_mode == ACQ_SINGLES) && (_nAxes == 1) && (_debug & DEBUG_BIG_BLOCK)) {
              /* Essentially NO least significant bit ("half" the number of crystals) */
              ax = (ax & 0xFFFFFFFE);
              ay = (ay & 0xFFFFFFFE);
              bx = (bx & 0xFFFFFFFE);
              by = (by & 0xFFFFFFFE);
            }
            r_theta = -1L;
            /* Get offsets */
            Errflg = Calc_Projection(ax, ay, bx, by, _crys_per_ring, _intrinsic_crystal_offset, 
                                     &calc_proj, &calc_theta, &calc_ring_diff);
            /* Sinogram position */
            if (_fan_beam) {
              //itmp = (ax * _crys_per_ring) + bx;
              r_theta = (ax * nprojs) + bx;
            } else {
              itmp = calc_proj + nprojs2;
              if ((itmp >= 0) && (itmp < nprojs)) {
                if ((calc_theta >= 0) && (calc_theta < nangs)) {
                  itmp += (calc_theta * nprojs);
                  r_theta = (int) itmp;
                }
              }
            }
          
            if (r_theta >= sino_size) {
              sprintf(ErrBuf, "\nExceeded sino_size: %d.", r_theta);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
            } else if (r_theta != -1) {
              /* Approach to handle 3D histogramming correctly */
            
              //if (theta_offset[itmp] < 0) {
              //  if ((ay - by) < 0) {
              //    itmp = (by << axial_shft) + ay; 
              //  } else {
              //    itmp = (ay << axial_shft) + by; 
              //  }
              //} else {
              //  if ((ay - by) < 0) {
              //    itmp = (ay << axial_shft) + by; 
              //  } else {
              //    itmp = (by << axial_shft) + ay; 
              //  }
              //}
              /* Approach to handle 3D histogramming correctly */
              /*
              if (theta_offset[itmp] < 0) {
                itmp = (by << axial_shft) + ay;
              } else {
                itmp = (ay << axial_shft) + by;
              }
              */
            
              /* Get axial offset */
              Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
              if ((ay - by) == calc_ring_diff) {
                itmp = (ay << axial_shft) + by;
              } else {
                itmp = (by << axial_shft) + ay;
              }
              sino_ptr = sino_offset[itmp];         /* Get axial offset */
              if (sino_ptr == -1) {
                /* Check for prompt or delay */
                if (prompt) {
                  _unhist_prompt_counter++;    /* Increment prompts or singles */
                  _unhist_true_counter++;      /* Increment trues count */
                } else {        /* The "rest" are delays */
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
                if (_horiz_cbm_flg) { 
                  if (_bin_type == SSRB) {
                    /* Get SSRB plane */
                    ssrb_pl = ay + by;
                    del_off = ssrb_pl + cbm_plane_offset[0];
                    if (del_off < 0) del_off += _max_Z;
                    if (del_off >= _max_Z) del_off -= _max_Z;
                    /* Get sinogram offset pointer */
                    sino_ptr += del_off;
                  } else {
                    /* Get absolute axis */
                    if (calc_axis < 0) del_axis = -calc_axis;
                    else del_axis = calc_axis;
                    ssrb_pl = ay + by;               /* Get SSRB plane value */
                    del_off = ssrb_pl - calc_plane_offset + cbm_plane_offset[del_axis];
                    if (del_off < 0) del_off += z_elems[del_axis];
                    if (del_off >= z_elems[del_axis]) del_off -= z_elems[del_axis];
                    /* Get sinogram offset pointer */
                    sino_ptr += del_off;    
                  } 
                }
                sino_offset_pl = sino_ptr;
                sino_ptr *= sino_size;
                if ((sino_ptr < 0) || (sino_ptr >= tot_sino_size)) {
                  if (_log_ptr != NULL) {
                    fprintf(_log_ptr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                    (sino_ptr + r_theta), _tot_coins);
                    fprintf(_log_ptr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d  %d  %d  %d  %d.\n", 
                                    sino_ptr, r_theta,
                                    ssrb_pl, calc_plane_offset, 
                                    cbm_plane_offset[del_axis], z_elems[del_axis], del_axis, 
                                    calc_ring_diff, _span, calc_axis);
                  }
                  fprintf(stderr, "\nBad sino_ptr %d at event # %I64d.\n", 
                                  (sino_ptr + r_theta), _tot_coins);
                  fprintf(stderr, "    sino_ptr: %d   r_theta: %d  %d  %d  %d  %d  %d  %d  %d  %d.\n", 
                                    sino_ptr, r_theta,
                                    ssrb_pl, calc_plane_offset, 
                                    cbm_plane_offset[del_axis], z_elems[del_axis], del_axis, 
                                    calc_ring_diff, _span, calc_axis);
                  skip_hist = SKIP_HIST;
                }
          
                itmpA = (ay * _crys_per_ring) + ax;      /* Crystal position */
                itmpB = (by * _crys_per_ring) + bx;      /* Crystal position */
                /* Check for "true" or "scatter" */
                if (skip_hist == DO_HIST) {
                  /* Check for prompt or delay */
					/*Aurelien - For each new event, the corresponding sinogram bin is updated of one times the drawing coefficient*/  
                  if (prompt) {
                    cur_sino[sino_ptr + r_theta] += selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*_dwell;
                    /* Do efficiencies ONLY for 0, +/-1 */
                    //if ((ay == by) || ((ay - 1) == by) || ((ay + 1) == by)) {
                      if (_acq_mode != ACQ_SINGLES) crys_hist[itmpA] +=selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]* _dwell;
                      crys_hist[itmpB] += selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*_dwell;
                    //}
                    if (_acq_mode == ACQ_SINGLES) {
                      bucket_hist[cur_bucket + itmpB] += selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*_dwell;
                    }
                    /* Increment plane histogram */
                    if (_span == 1) plane_profile[(ay + by) / 2] += selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*_dwell;
                    else plane_profile[ay + by] += selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*_dwell;
                    
                    /* Increment axial/transaxial prompt histogram */
                    //axial_prompt[sino_offset_pl] += rtmp;
                    
                    /* Check for debug output */
                    if (_debug & DEBUG_PTSRC_CALIB) {
                      if ((_tx_ay >= 0) && (_tx_ay < _axial_crys)) {
                        _pt_src_Z_calib[(_tx_ay * _max_Z) + (ay + by)] += 1;
                      }
                    }
                    
                    _prompt_counter++;    /* Increment prompts or singles */
                    _true_counter++;      /* Increment trues count */
					event_Counter++; /* Aurelien - Increment events counts */ 
                  } else {        /* The "rest" are delays */
                    /* Delays are ALWAYS separate now, subtract on output (except memory) */
                    if (((_output_mode == NormData) && (_norm_type == COMP_NORM)) || _limited_memory) {
                      cur_sino[delay_offset + sino_ptr + r_theta] -= selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*_dwell;
                    } else {
                      cur_sino[delay_offset + sino_ptr + r_theta] += selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*_dwell;
                    }
                    /* Increment axial/transaxial delay histogram */
                    //axial_delay[sino_offset_pl] += rtmp;
                    /* Check for debug output */
                    if (_debug & DEBUG_PTSRC_CALIB) {
                      if ((_tx_ay >= 0) && (_tx_ay < _axial_crys)) {
                        _pt_src_Z_calib[(_tx_ay * _max_Z) + (ay + by)] -= 1;
                      }
                    }
                    _delay_counter++;     /* Increment delays count */
                    _true_counter--;      /* Decrement trues count */
					event_Counter++; /* Aurelien - Increment events counts */ 
                    /* Do efficiencies ONLY for 0, +/-1 */
                    //if ((ay == by) || ((ay - 1) == by) || ((ay + 1) == by)) {
                    if (!(_debug & DEBUG_DIRECT_EFF) || 
                        ((_debug & DEBUG_DIRECT_EFF) && (ay == by))) {
                      /* Check for crystal histogramming approach */
                      if (_delays_usage == SEPARATE_DELAYS) {
                        crys_hist[tot_crys + itmpA] += selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*1;
                        crys_hist[tot_crys + itmpB] += selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*1;
                      } else if (_delays_usage == SUBTRACT_DELAYS) {
                        crys_hist[itmpA] -= selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*1;
                        crys_hist[itmpB] -= selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*1;
                      }
                        
                    }
                    //}
                    /* Decrement plane histogram */
                    if (_span == 1) plane_profile[(ay + by) / 2] -= selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*_dwell;
                    else plane_profile[ay + by] -= selection_Boot_Coeff[calc_theta*N+event_Counter/sub_Size]*_dwell;
                  }
                } else if (skip_hist == OFF_WINDOW_HIST) {        /* Must be a "scatter" event */
                  /* Check for prompt or delay scatter event */
                  if (prompt) {
                    cur_off_wind[sino_ptr + r_theta] += _dwell;
                    _scatter_counter++;    /* Increment scatter counter */
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else {        /* The "rest" are delays */
                    /* Delays are ALWAYS separate now, subtract on output */
                    cur_off_wind[delay_offset + sino_ptr + r_theta] += _dwell;
                    _scatter_delay_counter++;     /* Increment scatter delays count */ 
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                } else {                  /* No where to go, so it's "unhistogrammed" */
                  /* Check for prompt or delay */
                  if (prompt) {
                    _unhist_prompt_counter++;    /* Increment prompts or singles */
                    _unhist_true_counter++;      /* Increment trues count */
                  } else {        /* The "rest" are delays */
                    _unhist_delay_counter++;     /* Increment delays count */
                    _unhist_true_counter--;      /* Decrement trues count */
                  }
                  _skip_counter++;                /* Increment skip counter */
                }
                /* Check for dynamic framing by "counts" */
                if ((_dynflg == DYNAMIC_COUNTS) && (_true_counter >= _dyn_inc)) {
                  /* fprintf(stdout, "  Time_Val@BUMP: %x  %d  %d  cnt: %I64d\n", 
                                  time_val, _cur_time, _prev_time, _time_counter); */
                  /* Setup for output of dynamics */
                  _new_frame_time = _last_time_mark - _start_time; /* Get new frame start */
                  _end_of_frame = TRUE;       /* Set "end of frame" flag */ 
                }
                /* Get total coincidences... */
                _tot_coins++;
                if (next_coins <= _tot_coins) {
                  /* Get time for histogramming */
                  time(&t1);
                  del_t = difftime(t1, t0);
                  rtmp = (float) _tot_coins / (float) del_t;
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
                } else {        /* The "rest" are delays */
                  _unhist_delay_counter++;     /* Increment delays count */
                  _unhist_true_counter--;      /* Decrement trues count */
                }
                _skip_counter++;                /* Increment skip counter */
              }
            } else {
              /* Check for prompt or delay */
              if (prompt) {
                _unhist_prompt_counter++;    /* Increment prompts or singles */
                _unhist_true_counter++;      /* Increment trues count */
              } else {        /* The "rest" are delays */
                _unhist_delay_counter++;     /* Increment delays count */
                _unhist_true_counter--;      /* Decrement trues count */
              }
              _skip_counter++;                  /* Increment skip counter */
            }
          } else {
            /* Check for prompt or delay */
            if (prompt) {
              _unhist_prompt_counter++;    /* Increment prompts or singles */
              _unhist_true_counter++;      /* Increment trues count */
            } else {        /* The "rest" are delays */
              _unhist_delay_counter++;     /* Increment delays count */
              _unhist_true_counter--;      /* Decrement trues count */
            }
            _skip_counter++;                    /* Increment skip counter */
          }   
        } else {
          /* Check for prompt or delay */
          if (prompt) {
            _unhist_prompt_counter++;    /* Increment prompts or singles */
            _unhist_true_counter++;      /* Increment trues count */
          } else {        /* The "rest" are delays */
            _unhist_delay_counter++;     /* Increment delays count */
            _unhist_true_counter--;      /* Decrement trues count */
          }
          _unused_counter++;
        }   
      } else {      /* "Unused" events */
        /* Check for histogramming being on */
        if (_hist_on) {
          /* Check for prompt or delay */
          if (prompt) {
            _unhist_prompt_counter++;    /* Increment prompts or singles */
            _unhist_true_counter++;      /* Increment trues count */
          } else {        /* The "rest" are delays */
            _unhist_delay_counter++;     /* Increment delays count */
            _unhist_true_counter--;      /* Decrement trues count */
          }
          _skip_counter++;                    /* Increment skip counter */
        }
        _unused_counter++;
      }
      if (_debug_ptr && (_debug & DEBUG_TIME) && (_tot_coins > 2048000L)) break; 

    }
    /* Get time for histogramming */
    time(&t1);
    del_t = difftime(t1, t0);
    rtmp = (float) _tot_coins / (float) del_t;
    sprintf(ErrBuf, "Total events: %10I64d  at time %8.1f secs (processing %7d/sec).\r", 
                     _tot_coins, ((float) _elapsed_time / _time_ticks), (int) rtmp);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    fprintf(stdout, "\n");
    if (_acq_mode == ACQ_WINTXCOIN) {
      sprintf(ErrBuf, "Total invalid coincidences: %d.", eff_tot);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf); 
    }

    /* Get time for histogramming */
    time(&t1);
    del_t = difftime(t1, t0);
    rtmp = (float) _tot_coins / (float) del_t;
    sprintf(ErrBuf, " Histogramming time: %f secs at a process rate of %d/sec.", del_t, (int) rtmp);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    /* Check for input of detector efficiencies from file */
    if (_debug & DEBUG_IN_EFF) {
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, in_det_eff_file);
      fprintf(stdout, "Opening input detector eff file - %s.\n", str0);
      /* Open the file by just doing a read with "rb" */
      fptr = fopen(str0, "rb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening input detector eff file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE); 
      }
      /* Read detector efficiencies */
      for (i = 0; i < (num_sinos * _axial_crys); i++) {
        /* Input each ring */
        itmpA = fread((char *) &crys_hist[i * _crys_per_ring], sizeof(int), 
               _crys_per_ring, fptr);
        if (itmpA == 0) {                      /* Check for errors */
          sprintf(ErrBuf, "Error reading input detector eff file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          fclose(fptr);
          return(FAILURE);
        }
      }
      fclose(fptr);  
    }
         
    /* Check crystal efficiencies for < 0 and get total (NOTE only for "trues") */
    eff_tot = 0;
    for (i = 0; i < (_axial_crys * _crys_per_ring); i++) {
      if (crys_hist[i] < 0) crys_hist[i] = 0;
      eff_tot += crys_hist[i];
    }
    if (_eff_ptr != NULL)  {
      sprintf(ErrBuf, "Writing crystal efficiency histogram.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < (num_sinos * _axial_crys); i++) {
        /* Output each ring */
        fwrite(&crys_hist[i * _crys_per_ring], sizeof(int), 
               _crys_per_ring, _eff_ptr);
      }
    }
    /* Output the bucket histograms */
    if (_bucket_ptr != NULL)  {
      sprintf(ErrBuf, "Writing TX bucket histograms.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      for (i = 0; i < (_num_trans_modules * _axial_crys); i++) {
        /* Output each ring */
        fwrite(&bucket_hist[i * _crys_per_ring], sizeof(int), 
               _crys_per_ring, _bucket_ptr);
      }
    }
    
    /* Output the plane histograms */
    if (_plane_profile_ptr != NULL)  {
      sprintf(ErrBuf, "Writing plane profile histogram.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      fwrite(plane_profile, sizeof(int), _max_Z, _plane_profile_ptr);
    }
    
    // DFN 09/07/04  Added support for generating an estimate of the randoms, if needed
    if (_acq_mode != ACQ_SINGLES) {
      if (((_delay_counter == 0L) && (_delays_usage != NO_DELAYS)) || 
          (_delays_usage == SEPARATE_GENERATED_DELAYS) || 
          (_delays_usage == SUBTRACT_GENERATED_DELAYS)) {
        Errflg = generate_estimated_randoms(phist_data);
        if (Errflg) return(FAILURE);
      }
    }

    /* Now that the histogramming is finished, what do we do??? */
    switch (_output_mode) {
      case SinoData:
        /* Check for cont. bed motion */
        if (_horiz_cbm_flg) {
          /* Output the cont. bed motion histograms */
          _end_of_frame = TRUE;
          Errflg = output_cbm_sinograms(phist_data, _pout_info);
          if (Errflg) return(FAILURE);
        } else {
          /* Output the histograms */
          Errflg = output_sinogram(phist_data, _pout_info);
          if (Errflg) return(FAILURE);
        }
        sprintf(ErrBuf, "Histogrammed %d frames.", _frame_count);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        break;
      case AttnData:
        /* Generate and output the attenuation correction */
        if ((_nAxes == 1) && (_acq_mode == ACQ_SINGLES)) {
          Errflg = single_output_attn(phist_data, _pout_info);
        } else {
          Errflg = output_attn(phist_data, _pout_info);
        }
        if (Errflg) return(FAILURE);
        break;
      case NormData:
        /* Set internal listmode histogramming */
        _norm_list_done = TRUE;
        /* Check for the "type" of normalization */
        if ((_cyl_norm) && (_norm_type == COMP_NORM)) {
          /* Generate and output the normalization */
          Errflg = output_cyl_comp_norm(phist_data, _pout_info);
          if (Errflg) return(FAILURE);
        } else if ((!_cyl_norm) && (_norm_type == COMP_NORM)) {
          /* Generate and output the normalization */
          Errflg = output_comp_norm(phist_data, _pout_info);
          if (Errflg) return(FAILURE);
        } else {
          /* Generate and output the normalization */
          //Errflg = output_norm_inv(phist_data, _pout_info);
          Errflg = output_norm(phist_data, _pout_info);
          if (Errflg) return(FAILURE);
        }  
        break;
    }
    
    /* Check for free'ing memory */
    if (plane_profile != NULL) free((void *) plane_profile);

    
    /* Get time for writing "last" histogram */
    time(&t2);
    del_t = difftime(t2, t1);
    sprintf(ErrBuf, " Histogram writing time: %f secs.", del_t);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    return(SUCCESS);
}

