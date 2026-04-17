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
**   $Archive:   //CMSServer/PVCS/CCM/archives/Projects/Common/hist/hist_attn.c-arc  $
**  $Workfile:   hist_attn.c  $
**    $Author:   newport  $
**  $Revision:   1.1  $
**      $Date:   Apr 05 2005 14:25:52  $
**   $Modtime:   Apr 05 2005 10:58:06  $
**
*******************************************************************************/


/*

   hist_attn.c
   
    This file contains subroutines to do histogramming and output  
   of listmode data attenuation correction for microPET. 
   
   NOTE: microPET is a registered trademark of Concorde Microsystems, Inc.
   
    The routines contained within this file are:

            main


*/

#define HIST_ATTN_ROUTINES

/*   Include header for "support". Note that ALL globals and 
    structures are defined in this header file. */
#include "hist.h"
//#include "float.h"


/* Iterate_Attn_Consistency

     This subroutine corrects an attn sinogram for the block mask due to 
    buckets being turned on/off during a singles acquistion. This routine 
    uses the "bow-tie" consistency of a 2D FFT to iteratively fill in the 
    "missing" data. "attn" is a pointer to the input attn "float" sinogram. 
    "filled_attn" is a pointer to the output attn "float" sinogram that 
    has missing data iteratively filled and reprocessed. NOTE that "attn" 
    and "filled_attn" CAN be the same array, but it WILL be altered. NOTE 
    that the input attn sinogram is NOT altered during processing if "attn" 
    and "filled_attn" are different arrays. Also, it is assumed that the 
    environment for the iterations has been setup with previous calls to 
    "Create_Study_Fourier_Rebin_Map" and "Generate_Fourier_Rebin_Map". Also, 
    "Free_Fourier_Rebin_Map" will need to be called AFTER all sinograms 
    have been processed. 

*/

int Iterate_Attn_Consistency(float *attn, float *filled_attn)
{
    int i, j, Errflg, nprojs, nangs, sino_size;
    int nprojs_d2, nprojs_d4, nprojs_d8, nangs_d2;
    
    float *tmp_attn;
    
    time_t t0;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    
    nprojs = _study_projs;                    /* Get # of projection elements */
    nprojs_d2 = nprojs / 2;                 /*   1/2 of projection elements */
    nprojs_d4 = nprojs_d2 / 2;              /*   1/4 of projection elements */
    nprojs_d8 = nprojs_d4 / 2;              /*   1/8 of projection elements */
    nangs = _def_angles;                    /*   and # of transaxial angles */
    nangs_d2 = nangs / 2;                   /*   1/2 of transaxial angles */
    sino_size = nangs * nprojs;             /*   sinogram size */
    
    /* Create a "temp" attn sinogram for scratch */
    tmp_attn = (float *) malloc((unsigned int) sino_size * sizeof(float));
    if (tmp_attn == NULL) {
      sprintf(ErrBuf, "(Iterate_Attn_Consistency) Memory allocation error for temporary attn: %ul bytes.", 
              ((unsigned int) sino_size * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);
    }
    
    /* Take the log, we should ONLY be using the "projection-equivalent" for this (fill "temp") */
    flog(attn, tmp_attn, sino_size);
    
    /* Iterate the data using the consistency requirement */
    for (i = 0; i < _bow_tie_iterations; i++) {
      /* Zero the output attn */
      fzero(filled_attn, sino_size);
      /* Do the "bow-tie" consistency */
      Errflg = Sinogram_Bow_Tie_Consistency(tmp_attn, filled_attn, nprojs, nangs, FALSE, 
                                            _pconsist_map, &ErrBuf[0]);
      if (Errflg) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free any allocated memory */
        free((void *) tmp_attn);
        return(FAILURE);
      }
      /* Fill ONLY the "missing/bad" regions */
      for (j = 0; j < sino_size; j++) {
        if (_block_mask[j] == 0.0F) {
          /* Check for "valid" data */
          if (filled_attn[j] > 0.0F) tmp_attn[j] = filled_attn[j];
          else tmp_attn[j] = 0.0F;
        }
      }
    }
    /* Take the "exp", we should now put it into the attn ("filled", also, no "-") */
    fexp(tmp_attn, filled_attn, sino_size);
    
    /* Free any allocated memory */
    free((void *) tmp_attn);
    return(SUCCESS);
}


/* scatter_correct_TX

     This subroutine corrects a TX sinogram for scatter. "tx_sino" is 
    a pointer to the TX "float" sinogram. "blank_sino" is a pointer to the 
    "float" blank sinogram. "tx_corrected" is a pointer to the "corrected" 
    TX "float" sinogram. The scatter correction is based on the assumption 
    that the TX and blank data were generated using a point source and 
    single scatter. NOTE that it is assumed that the scatter profile has 
    been previously generated using "generate_scatter_profile".

*/

int scatter_correct_TX(float *tx_sino, float *blank_sino, 
                       float *tx_corrected, float *scatter)
{
    int i, j, Errflg, nprojs, nangs, sino_size;
    int nprojs_d2, nprojs_d4, nprojs_d8, nangs_d2;
    int cnt, opp_view;
    
    float crys_rad, rtmp, rtmpA, min_max[2];
    float scat_frac, tan_max, max_scat_ang, x0, y0, xc, yc, ang, dt_fact;
    float *tx_ptr, *c_tx_ptr, *scat_ptr;
    float *arc_corr, *c_o_m, *x_crys, *y_crys, *kern;
    
    time_t t0;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    
    nprojs = _study_projs;                    /* Get # of projection elements */
    nprojs_d2 = nprojs / 2;                 /*   1/2 of projection elements */
    nprojs_d4 = nprojs_d2 / 2;              /*   1/4 of projection elements */
    nprojs_d8 = nprojs_d4 / 2;              /*   1/8 of projection elements */
    nangs = _def_angles;                    /*   and # of transaxial angles */
    nangs_d2 = nangs / 2;                   /*   1/2 of transaxial angles */
    sino_size = nangs * nprojs;             /*   sinogram size */
    /* Set maximum scatter angle in radians */
    max_scat_ang = (_max_scatter_angle * (float) _PI) / 180.0F;
    tan_max = (float) tan(max_scat_ang);
    /* Get the singles deadtime parameter */
    dt_fact = _pModel->singles_deadtime;
    
    /* Calculate the "crystal radius" based on the number of crystals */
    crys_rad = (float) _crys_per_ring / (2.0F * (float) _PI);
    
    /* Generate the x/y positions of the crystal based on the "crystal radius" */
    x_crys = (float *) malloc((unsigned int) nprojs * sizeof(float));
    if (x_crys == NULL) {
      sprintf(ErrBuf, "(scatter_correct_TX) Memory allocation error for x_crys: %ul bytes.", 
              ((unsigned int) nprojs * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    y_crys = (float *) malloc((unsigned int) nprojs * sizeof(float));
    if (y_crys == NULL) {
      sprintf(ErrBuf, "(scatter_correct_TX) Memory allocation error for y_crys: %ul bytes.", 
              ((unsigned int) nprojs * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      free((void *) x_crys);      
      return(FAILURE);     
    }
    for (i = 0; i < nprojs; i++) {
      rtmp = (float) (i - nprojs_d2) / crys_rad;
      x_crys[i] = crys_rad * (float) sin(rtmp);
      y_crys[i] = crys_rad * (float) cos(rtmp);
    }
    
    /* Generate an arc correction based on the number of crystals */
    arc_corr = (float *) malloc((unsigned int) nprojs * sizeof(float));
    if (arc_corr == NULL) {
      sprintf(ErrBuf, "(scatter_correct_TX) Memory allocation error for arc correction: %ul bytes.", 
              ((unsigned int) nprojs * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      free((void *) y_crys);
      free((void *) x_crys);
      return(FAILURE);     
    }
    for (i = 0; i < nprojs_d2; i++) {
      rtmp = crys_rad * (float) sin((float) i / crys_rad);
      arc_corr[nprojs_d2 + i] = (float) nprojs_d2 + rtmp;
      if (i != 0) arc_corr[nprojs_d2 - i] = (float) nprojs_d2 - rtmp;
    }
    /* Fix the "odd" man */
    arc_corr[0] = (float) nprojs_d2 - (crys_rad * (float) sin((float) nprojs_d2 / crys_rad));
    
    /* Calculate the "uncorrected" attenuation correction */
    _tx_scatter_correct = FALSE;            /* Turn it off, for now */
    Errflg = generate_attn(tx_sino, blank_sino, tx_corrected, scatter);
    if (Errflg) {
      sprintf(ErrBuf, "(scatter_correct_TX) Error during generation of atten data for TX scatter correction.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      free((void *) arc_corr);
      free((void *) y_crys);
      free((void *) x_crys);
      return(FAILURE);
    }
    _tx_scatter_correct = TRUE;             /* Turn it back on, since we know it's set */
    
    /* Smooth the attenuation correction, smooth it good */
    ErrStr = convolve_2D(tx_corrected, tx_corrected, nprojs, nangs, BoxCar, BoxCar, -1, -1);
    if (ErrStr != NULL) {
      if (_log_ptr != NULL) {
        fprintf(_log_ptr, "(scatter_correct_TX) Error during smoothing of atten data for TX scatter correction.\n");
        fprintf(_log_ptr, "  %s\n", ErrStr);
      }
      fprintf(stderr, "(scatter_correct_TX) Error during smoothing of atten data for TX scatter correction.\n");
      fprintf(stderr, "  %s\n", ErrStr);
      free((void *) arc_corr);
      free((void *) y_crys);
      free((void *) x_crys);
      return(FAILURE);
    }
    /* Find the minimum and maximum in smoothed attenuation correction */
    fmin_max(tx_corrected, min_max, sino_size);
    //fprintf(stdout, "   Maximum attn value: %f.\n", min_max[1]);
    
    /* Check to see if this "plane" needs to be corrected */
    if (min_max[1] > ATTN_MIN_SCAT) {
      /* Take the "log" of the attenuation correction */
      flog(tx_corrected, tx_corrected, sino_size);
      /* Find the center of mass at each view angle */
      c_o_m = (float *) malloc((unsigned int) nangs * sizeof(float));
      if (c_o_m == NULL) {
        sprintf(ErrBuf, "(scatter_correct_TX) Memory allocation error for center of mass: %ul bytes.", 
                ((unsigned int) nangs * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        free((void *) arc_corr);
        free((void *) y_crys);
        free((void *) x_crys);
        return(FAILURE);     
      }
      for (i = 0; i < nangs; i++) {
        c_o_m[i] = center_of_mass(&tx_corrected[i * nprojs], nprojs_d8, nprojs);
      }
      /* Get the number of projections that exceed a threshold mu*x */
      cnt = 0;
      for (i = 0; i < sino_size; i++) {
        if (tx_corrected[i] > LOG_ATTN_SCAT_THRESHOLD) cnt++;
      }
      //fprintf(stdout, "  cnt: %d  percent: %f\n", cnt, (float) cnt / (float) sino_size);
      /* Set the default scatter fraction */
      scat_frac = _percent_scatter;
      /* This is where a scatter fraction based on object size & mu is calculated */
      
      /* Create the scatter profile */
      kern = (float *) malloc((unsigned int) nprojs * sizeof(float));
      if (kern == NULL) {
        sprintf(ErrBuf, "(scatter_correct_TX) Memory allocation error for scatter kernel: %ul bytes.", 
                ((unsigned int) nprojs * sizeof(float)));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
    
        /* Free any allocated memory */
        free((void *) arc_corr);
        free((void *) y_crys);
        free((void *) x_crys);
        return(FAILURE);     
      }
      /* Get pointers to sinograms */
      tx_ptr = tx_sino;
      c_tx_ptr = tx_corrected;
      scat_ptr = scatter;
      /* Compute corrections at each view angle */
      for (i = 0; i < nangs; i++) {
        /* Use the center of mass and opposite angle to get (x,y) at current view angle */
        opp_view = ((i + nangs_d2) % nangs);
        x0 = arc_corr[(int) c_o_m[i]] - (float) nprojs_d2;
        y0 = -(arc_corr[(int) c_o_m[opp_view]] - (float) nprojs_d2);
        
        /* Compute scatter profile at each crystal */
        for (j = 0; j < nprojs; j++) {
          kern[j] = 0.0;
          xc = x_crys[j] - x0;
          yc = y_crys[j] - y0;
          rtmp = xc / tan_max;
          if (yc != 0.0) {
            ang = xc / yc;
            kern[j] = generate_scatter_at_angle(ang, max_scat_ang);
          }
        }
        /* Smooth the scatter profile */
        convolve(kern, kern, nprojs, BoxCar, -1);
        /* Get the total of the scatter and normalize the scatter */
        rtmp = ftotal(kern, nprojs);
        if (rtmp != 0.0F) {
          rtmp = (1.0F / rtmp);
          for (j = 0; j < nprojs; j++) kern[j] *= rtmp;
        } else {
          /* Bad sum, just clear the scatter */
          fzero(kern, nprojs);
        }
        /* Get the total for the current TX view angle */
        rtmpA = ftotal(tx_ptr, nprojs);
        
        /* Compute corrected TX */
        for (j = 0; j < nprojs; j++) {
          rtmp = scat_frac * rtmpA * kern[j];
          if (scat_ptr != NULL) *scat_ptr = rtmp;
          *c_tx_ptr = ((float) exp(-dt_fact * *c_tx_ptr) * (*tx_ptr - rtmp));
          //if (scat_ptr != NULL) *scat_ptr = *c_tx_ptr;
          /* Increment pointers */
          tx_ptr++;
          c_tx_ptr++;
          if (scat_ptr != NULL) scat_ptr++;
        }
      }
      
      /* Free any allocated memory */
      free((void *) c_o_m);
      free((void *) kern);
    } else {
      /* No need to correct TX sinogram, just copy it to the "corrected" sinogram */
      fcopy(tx_sino, tx_corrected, sino_size);
    }
    
    /* Free any allocated memory */
    free((void *) arc_corr);
    free((void *) y_crys);
    free((void *) x_crys);
    return(SUCCESS);
}


/* generate_attn

      This subroutine generates and outputs the attenuation 
     correction data for the current TX sinogram and blank. If 
     "_tx_scatter_correct" is TRUE, the TX sinogram is scatter 
     corrected BEFORE the attenuation correction is generated.

*/

int generate_attn(float *tx_sino, float *blank_sino, float *attn, float *scatter)
{
    int i, Errflg, itmp, nprojs, nangs, sino_size;
    
    float rtmp, attn_avg;
    
    time_t t0;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
    //fprintf(stdout, "Nprojs: %d  nangs: %d   sino_size: %d.\n", 
    //        nprojs, nangs, sino_size);
    
    /* Check for TX scatter correction BEFORE calculating attenuation correction */
    if (_tx_scatter_correct) {
      if (_acq_mode == ACQ_WINTXCOIN) {
        /* Assume that the scatter sinogram has been passed in, so subtract from TX sino */
        for (i = 0; i < sino_size; i++) {
          attn[i] = tx_sino[i] - scatter[i];
        }
      } else {
        Errflg = scatter_correct_TX(tx_sino, blank_sino, attn, scatter);
        if (Errflg) {
          sprintf(ErrBuf, "Error in correcting TX sinogram for scatter.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
      }
    } else {
      /* Just set the attn sino to the TX sino */
      for (i = 0; i < sino_size; i++) {
        attn[i] = tx_sino[i];
      }
    }
    /* Now calculate the attenuation correction factors */
    attn_avg = 0.0;         /* Clear average */
    itmp = 0;               /* Clear count */
    for (i = 0; i < sino_size; i++) {
      // DFN 05/29/03 Added masking for ONLY singles
      if (_acq_mode == ACQ_SINGLES) {
        rtmp = blank_sino[i] * _block_mask[i];
      } else {
        rtmp = blank_sino[i];
      }
      //rtmp = blank_sino[i];
      /* Check for zeroes */
      if ((rtmp > 0.0F) && (attn[i] > 0.0F)) {
        if (ISNAN((double) rtmp)) {
          sprintf(ErrBuf, "   Error - blank has a value that is NaN.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        if (ISNAN((double) attn[i])) {
          sprintf(ErrBuf, "   Error - TX has a value that is NaN.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        rtmp = (attn[i] / rtmp);
        // DFN 09/20/04  Added support for "scaling" the attenuation for non-511keV sources
        if (_non_511keV_scaling && (_non_511keV_scaling_factor != 1.0F) && 
            (rtmp < 1.0F) && (rtmp > MIN_ATTN_INV)) {
          /* Get "current" mu*l with "scaling" */
          //rtmp = (float) pow((double) rtmp, (double) (_non_511keV_scaling_factor * 0.9036F));
          rtmp = (float) pow((double) rtmp, (double) (_non_511keV_scaling_factor));
          /* Adjust the factor based on slope/intercept */
          //rtmp = ((1.3403F * rtmp) - 0.3897F);
          //rtmp = ((0.9130F * rtmp) + 0.0536F);
        }
        if (rtmp <= MIN_ATTN_INV) {   /* "Bad" one - too big */
          attn[i] = MAX_ATTN_CORR;
        } else if (rtmp > 1.0F) {      /* "Bad" one - too small */
          attn[i] = 1.0F;
        } else {                      /* Ahhh, just right */
          attn[i] = 1.0F / rtmp;
          if (ISNAN((double) attn[i])) {
            sprintf(ErrBuf, "   Error - Attenuation correction has a value that is NaN.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            return(FAILURE);
          }
          /* Add "good ones" to average */
          attn_avg += attn[i];
          itmp++;                 /* Increment count */
        }
      } else {                    /* "Bad" one - no data... */
        attn[i] = 1.0;
      }
    }
    /* Get average attn value */
    attn_avg = (attn_avg / (float) itmp);
    for (i = 0; i < sino_size; i++) {
      /* Change only the "bad" big ones */
      if (attn[i] >= MAX_ATTN_CORR) attn[i] = attn_avg;
    }
    
    /* Check for output TX scatter correction file */
    if (_tx_scatter_file) {
      /* Output each "float" atten sinogram */
      ErrStr = Data_Write(_pscat_info, (char *) scatter, 
                          PROC_FLOAT, (unsigned int) sino_size);
      if (ErrStr != NULL) {
        return(FAILURE);
      }
    }
    
    // DFN 03/01/05  Added support for applying "bow-tie" consistency to attn
    if (_attn_consist_flg) {
      Errflg = Iterate_Attn_Consistency(attn, attn);
      if (Errflg) return(FAILURE);
    }
    
    return(SUCCESS);
}


/* smooth_crystal

      This subroutine smooths a "float" sinogram along the "crystal" directions. 

*/

int smooth_crystal(float *psino)
{
    int i, Errflg, cpr_d2, nprojs, nprojs_d2, nangs, sino_size, opp_crys;
    int itmp, ax, bx;
    int del_trim, span2, tot_crys;
    int calc_proj, calc_theta, calc_ring_diff;
    
    float *fcrys_smooth=NULL, *fray_smooth=NULL;
    
    time_t t0;
    
    char ErrBuf[STRLEN];
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;            /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                    /* Get # of projection elements */
    nprojs_d2 = nprojs / 2;                 /*   and 1/2 of them */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    
    /* Setup the "float" output sinogram */
    fcrys_smooth = (float *) malloc((unsigned int) sino_size * sizeof(float));
    if (fcrys_smooth == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float crystal smoothing sinogram: %ul bytes.", 
              ((unsigned int) sino_size * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    /* Setup the "float" smoothing array */
    fray_smooth = (float *) malloc((unsigned int) (2 * nprojs) * sizeof(float));
    if (fray_smooth == NULL) {
      /* Free any memory */
      if (fcrys_smooth != NULL) free((void *) fcrys_smooth);
      sprintf(ErrBuf, " Memory allocation error for float crystal smoothing projections: %ul bytes.", 
              ((unsigned int) (2 * nprojs) * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    
    /* Clear temporary sinogram */
    fzero(fcrys_smooth, sino_size);
    /* Run through each "crystal" and smooth in the crystal direction */
    for (ax = 0; ax < _crys_per_ring; ax++) {
      /* One must do EVERY crystal */
      opp_crys = 0;
      for (bx = 0; bx < _crys_per_ring; bx++) {
        /* Do ONLY for "different" transaxial crystals, just to "simplify" */
        if (ax != bx) {
          /* Get offsets (just use the "first" ring as "y") */
          Errflg = Calc_Projection(ax, 0, bx, 0, _crys_per_ring, _intrinsic_crystal_offset, 
                                   &calc_proj, &calc_theta, &calc_ring_diff);
          /* Sinogram position */
          itmp = calc_proj + nprojs_d2;
          if ((itmp >= 0) && (itmp < nprojs)) {
            if ((calc_theta >= 0) && (calc_theta < nangs)) {
              /* It's a "valid" LOR, process it */
              itmp += (calc_theta * nprojs);
              fray_smooth[opp_crys] = psino[itmp];
              /* Increment opposite crystal count */
              opp_crys++;
            }
          }
        }
      }
      /* Check for at least ONE crystal */
      if (opp_crys > 0) {
        /* Smooth it... */
        convolve(fray_smooth, fray_smooth, opp_crys, BoxCar, -1);
        /* Run through the crystal again and save it... */
        i = 0;
        for (bx = 0; bx < _crys_per_ring; bx++) {
          /* Do ONLY for "different" transaxial crystals, just to "simplify" */
          if (ax != bx) {
            /* Get offsets (just use the "first" ring as "y") */
            Errflg = Calc_Projection(ax, 0, bx, 0, _crys_per_ring, _intrinsic_crystal_offset, 
                                     &calc_proj, &calc_theta, &calc_ring_diff);
            /* Sinogram position */
            itmp = calc_proj + nprojs_d2;
            if ((itmp >= 0) && (itmp < nprojs)) {
              if ((calc_theta >= 0) && (calc_theta < nangs)) {
                /* It's a "valid" LOR, process it */
                itmp += (calc_theta * nprojs);
                fcrys_smooth[itmp] += fray_smooth[i];
                /* Increment opposite crystal count */
                i++;
              }
            }
          }
        }
      }
    }
    
    /* Each projection in the sinogram had a 2 crystal contribution, take the "average", and output */
    for (i = 0; i < sino_size; i++) {
      psino[i] = fcrys_smooth[i] / 2.0F;
    }
    
    /* Free any memory */
    if (fray_smooth != NULL) free((void *) fray_smooth);
    if (fcrys_smooth != NULL) free((void *) fcrys_smooth);
    
    return(SUCCESS);
}


/* smooth_attn

      This subroutine threshold smooths the current attenuation correction frame. 

*/

int smooth_attn(pHist_Data phist_data)
{
    int j, k, Errflg, cpr_d2, nprojs, nangs, sino_size;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, span2, tot_crys;
    
    int *crys_hist=NULL, *ltmp_ptr=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *sino=NULL, *cur_sino=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    
    float *tx_sino=NULL, *blank=NULL;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL, *attn=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    
    time_t t0;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
    sprintf(ErrBuf, "Threshold smoothing attenuation data.");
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
     
    /* Run through each "axis" and smooth in the RZ direction */
    for (j = 0; j < _Smooth_Iters; j++) {
      if (_verbose) fprintf(stdout, "  Iteration %d.\n", j);
      /* Point to the float atten array */
      attn = phist_data->attn;
      for (k = 0; k < _nAxes; k++) {
        /* Smooth using a threshold */
        ErrStr = threshold_convolve_3D(attn, attn, 
                    nprojs, nangs, z_elems[k], 
                    _Smooth, _Smooth, _Smooth, 
                    -1, -1, -1, _Smooth_Threshold);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Move the pointer */
        attn += (z_elems[k] * sino_size);
        /* Check for oblique axis */
        if (k != 0) {
          /* Smooth using a threshold */
          ErrStr = threshold_convolve_3D(attn, attn, nprojs, nangs, 
                      z_elems[k], _Smooth, _Smooth, _Smooth, 
                      -1, -1, -1, _Smooth_Threshold);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          }
          /* Move the pointer */
          attn += (z_elems[k] * sino_size);
        }
      }
    }
    
    return(SUCCESS);
}


/* single_output_attn

      This subroutine generates and outputs the attenuation 
     correction data from the internally histogrammed listmode data for an 
     SSRB dataset. An R/Z convolution and crystal-based smoothing are applied.

*/

int single_output_attn(pHist_Data phist_data, pData_Info pattn_info)
{
    int i, j, k, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size;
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
    int *sino=NULL, *off_wind=NULL, *cur_sino=NULL, *cur_off_wind=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    int *tmp_scat=NULL, *tmp_scat_dels=NULL;
    
    float rtmp, frmin, frmax;
    float blscale, txscale, sc_frmin, sc_frmax, decay_factor, gating_factor;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL, *scatter_profile=NULL, *scatter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    
    double del_t, del_scan;
    time_t t0, t1, txscan_tm, blank_tm;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &pattn_info->main_hdr;
    psub_hdr = &pattn_info->sub_hdr;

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
    off_wind = phist_data->off_wind; /* Integer "off window" sinogram for TX scatter */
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
        local_events[1] = TRUES;        /*   "really" not used */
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
    
    /* Get pointer to starting sino */
    cur_sino = sino;
     
    /* Calculate the attenuation factors using the "blank" and 
       assuming, for now, that the activity AND the histogramming 
       method for the "blank" and the transmission are the same. */ 
    
    /* Read "blank" as "floats" and assume "atten" is "floats" */
    sprintf(ErrBuf, "Calculating atten factors %4d at time %8.1f secs.                               ", 
                       _frame_count, ((float) _elapsed_time / _time_ticks));
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Set subheader to current values */
    /* Data file pointer */
    Update_Data_Pointer(pattn_info);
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
      // DFN 07/30/04 Find and apply decay correction from TX to blank scans (or vice versa)
      /* Get TX scan start time */
      ErrStr = Date_strtotime_t(pmain_hdr->scan_time, &txscan_tm);
      if (ErrStr == NULL) {     /* ONLY do if no errors */
        /* Get blank scan start time */
        ErrStr = Date_strtotime_t(_pblank_info->main_hdr.scan_time, &blank_tm);
        if (ErrStr == NULL) {     /* ONLY do if no errors */
          /* First, assume that TX scan was AFTER blank */
          del_scan = difftime(txscan_tm, blank_tm);
          if (del_scan >= (double) 0.0F) {
            /* Calculate "global" correction back to blank time */
            decay_factor *= (float) exp(_lambda * del_scan);
          } else {
            /* Nope, TX scan was BEFORE blank */
            del_scan = difftime(blank_tm, txscan_tm);
            if (del_scan >= (double) 0.0F) {
              /* Calculate "global" correction back to TX time */
              decay_factor = (decay_factor / (float) exp(_lambda * del_scan));
            }
          }
        }
      }
    } else {
      decay_factor = 1.0F;
      psub_hdr->decay_correction = 1.0F;
    }
    /* Calculate the scale factor, apply to attn BEFORE checking for <1.0. 
         Stored scale factor is 1.0 */
    psub_hdr->scale_factor = 1.0;
    /* Check for output TX scatter correction file */
    if (_tx_scatter_file) {
      /* Copy current input TX subheader to attn subheader */
      ErrStr = Sub_Hdr_Copy(&pattn_info->sub_hdr, &_pscat_info->sub_hdr);
      if (ErrStr != NULL) {
        sprintf(ErrBuf, "Error copying atten subheader to TX scatter subheader.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);
      }
      /* Data file pointer */
      Update_Data_Pointer(_pscat_info);
      /* Calculate the scale factor, apply to attn BEFORE checking for <1.0. 
           Stored scale factor is 1.0 */
      _pscat_info->sub_hdr.scale_factor = 1.0;
    }
    // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
    /* DFN 05/29/03 Modified to multiply both scale factors
    blscale = (_pblank_info->sub_hdr.scale_factor / 
                               _plist_info->sub_hdr.scale_factor) * 
                             (psub_hdr->frame_duration / 
                               _pblank_info->sub_hdr.frame_duration);
    */
    blscale = _pblank_info->sub_hdr.scale_factor /  
                               _pblank_info->sub_hdr.frame_duration;
    txscale = (_plist_info->sub_hdr.scale_factor * decay_factor * gating_factor) /  
                             (psub_hdr->frame_duration * _randoms_scale_factor);
    // DFN 08/26/04 Adjust scale factor if a "dwell" corrected dataset
    if (_acq_mode != ACQ_COIN) {
      txscale = (txscale / DWELL_FACTOR);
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
      /* Check for deadtime correction - singles SHOULD be available */
      /* Check for global estimate */
      if ((_deadtime_type == GlobalSinglesEst) && (_acq_mode != ACQ_SINGLES)) {
        /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
        /* Compute deadtime correction using non-paralyzable model */
        psub_hdr->deadtime_correction = Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
        /* Deadtime correction should always be >= 1.0 */
        if (psub_hdr->deadtime_correction < 1.0F) psub_hdr->deadtime_correction = 1.0F;
        /* Put deadtime correction into current scale factor */
        txscale = (txscale * psub_hdr->deadtime_correction);
      }
    } else {
      /* Set number of singles rates in array to "0" */
      pmain_hdr->number_of_singles = 0;
      psub_hdr->number_of_singles = 0;
    }
    
    // DFN 08/10/04  Added support for a cont. bed motion TX scan
    if (_bed_motion == Cont_Bed_Motion) {
      /* Clear a temporary sinogram */
      fzero(attn, sino_size);
      /* Assume that it's ALWAYS SSRB only */
      for (i = 0; i < _pblank_info->main_hdr.z_dim; i++) {
        /* First read the current blank sinogram */
        rtn_cnt = Data_Read(_pblank_info, (char *) blank, 
                            PROC_FLOAT, sino_size);
        if (rtn_cnt != sino_size) {     /* Check for errors */
          ErrStr = Data_Error(_pblank_info);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Add "plane" blank to cont. bed motion "equivalent" */
        for (j = 0; j < sino_size; j++) {
          attn[j] += blank[j];
        }
      }
      /* Store "total" blank for use later */
      for (j = 0; j < sino_size; j++) {
        blank[j] = (blscale * attn[j] / (float) _pblank_info->main_hdr.z_dim);
      }
      /* Clear temporary sinogram, just to be sure */
      fzero(attn, sino_size);
    } else {
      /* Point to the blank array */
      blank = phist_data->blank;
      /* Read in ALL of the blank and TX */
      for (i = 0; i < _tot_Z; i++) {
        /* First read the current blank sinogram */
        rtn_cnt = Data_Read(_pblank_info, (char *) blank, 
                            PROC_FLOAT, sino_size);
        if (rtn_cnt != sino_size) {     /* Check for errors */
          ErrStr = Data_Error(_pblank_info);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Scale blank to account for scan time differences, etc. */
        for (j = 0; j < sino_size; j++) {
            blank[j] *= blscale;
        }
        /* Increment pointer */
        blank += sino_size;
      }
    }
    /* Point to the atten array */
    attn = phist_data->attn;
    /* Read in ALL of the blank and TX */
    for (i = 0; i < _tot_Z; i++) {
      /* Get pointer to current sinogram */
      tmp_ptr = &sino[i * sino_size];
      /* Scale TX to account for scan time differences, etc. */
      for (j = 0; j < sino_size; j++) {
        attn[j] = (float) tmp_ptr[j] * txscale;
      }
      /* Increment pointers */
      attn += sino_size;
    }
    /* Point to the atten and blank arrays */
    attn = phist_data->attn;
    blank = phist_data->blank;
    // DFN 09/21/04 Added support for convolving in 3D AND along crystal direction
    if (TRUE) {
      for (i = 0; i < _tot_Z; i++) {
        Errflg = smooth_crystal(&attn[i * sino_size]);
        if (Errflg) return(FAILURE);
      }
      ErrStr = convolve_3D(attn, attn, nprojs, nangs, _tot_Z, 
                           BoxCar, NoConvType, BoxCar, -1, -1, -1);
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        return(FAILURE);
      }
      if (_bed_motion != Cont_Bed_Motion) {
        for (i = 0; i < _tot_Z; i++) {
          Errflg = smooth_crystal(&blank[i * sino_size]);
          if (Errflg) return(FAILURE);
        }
        ErrStr = convolve_3D(blank, blank, nprojs, nangs, _tot_Z, 
                             BoxCar, NoConvType, BoxCar, -1, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }   /* End of "crystal/convolve" correction */
    
    //
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      /* Point to the atten and blank arrays */
      attn = phist_data->attn;
      blank = phist_data->blank;
      frmin = LARGEF;                      /* Minimum value in frame */
      frmax = NLARGEF;                     /* Maximum value in frame */
      sc_frmin = LARGEF;                   /* Minimum value in TX scatter frame */
      sc_frmax = NLARGEF;                  /* Maximum value in TX scatter frame */
      for (j = 0; j < _tot_Z; j++) {
        /* Get array for processing */
        for (k = 0; k < sino_size; k++) {
          fsino[k] = attn[k];
        }
        /* Now calculate the attenuation correction factors */
        Errflg = generate_attn(fsino, blank, attn, scatter);
        if (Errflg) {
          fprintf(stdout, "Error during generation of atten data.\n");
          return(FAILURE);
        }
        /* Check for output TX scatter correction file */
        if (_tx_scatter_file) {
          /* Check for min and max in this plane */
          for (k = 0; k < sino_size; k++) {
            if (scatter[k] < sc_frmin) sc_frmin = scatter[k];     /* Minimum? */
            if (scatter[k] > sc_frmax) sc_frmax = scatter[k];     /* Maximum? */
          }
        }
        
        /* Check for min and max in this plane */
        for (k = 0; k < sino_size; k++) {
          if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
          if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
        }
        /* Check for single axis */
        if (_nAxes == 1) {
          if (_Smooth_Iters < 1) {
            /* Output each "float" atten sinogram */
            ErrStr = Data_Write(pattn_info, (char *) attn, 
                                PROC_FLOAT, (unsigned int) sino_size);
            if (ErrStr != NULL) {
              return(FAILURE);
            }
          }
          /* Increment pointers */
          attn += sino_size;
          if (_bed_motion != Cont_Bed_Motion) blank += sino_size;
        } else {
          /* Output each "float" atten sinogram */
          ErrStr = Data_Write(pattn_info, (char *) attn, 
                              PROC_FLOAT, (unsigned int) sino_size);
          if (ErrStr != NULL) {
            return(FAILURE);
          }
        }
      }
      /* Check for smoothing... */
      if (_Smooth_Iters > 0) {
        if (_verbose) fprintf(stdout, "Threshold smoothing atten data.\n");
        Errflg = smooth_attn(phist_data);
        if (Errflg) {
          sprintf(ErrBuf, "Error during threshold smoothing of atten data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          return(FAILURE);
        }
        if (_verbose) fprintf(stdout, "Output smoothed atten data.\n");
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        /* Point to the float atten array */
        attn = phist_data->attn;
        for (j = 0; j < _tot_Z; j++) {
          /* Check for min and max in this plane */
          for (k = 0; k < sino_size; k++) {
            if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
            if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
          }
          /* Output each "float" atten sinogram */
          ErrStr = Data_Write(pattn_info, (char *) attn, 
                              PROC_FLOAT, (unsigned int) sino_size);
          if (ErrStr != NULL) {
            return(FAILURE);
          }
          attn += sino_size;
        }
      }
      psub_hdr->minimum = frmin / _randoms_scale_factor;             /* Minimum value in frame */
      psub_hdr->maximum = frmax / _randoms_scale_factor;             /* Maximum value in frame */
      if (_verbose) fprintf(stdout, "Output frame header.\n");
      /* "frame" done, so update "header" */
      ErrStr = Frame_End(pattn_info, 
                         _input_frame, _input_event, _input_gate, _input_bed);
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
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
      
      /* Check for output TX scatter correction */
      if (_tx_scatter_file) {
        _pscat_info->sub_hdr.minimum = sc_frmin;             /* Minimum value in frame */
        _pscat_info->sub_hdr.maximum = sc_frmax;             /* Maximum value in frame */
        if (_verbose) fprintf(stdout, "Output frame header.\n");
        /* "frame" done, so update "header" */
        ErrStr = Frame_End(_pscat_info, 
                           _input_frame, _input_event, _input_gate, _input_bed);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }

    _frame_count++;                   /* Increment frame count */
    
    /* Get time for writing attenuation correction */
    time(&t1);
    del_t = difftime(t1, t0);
    //fprintf(stdout, " Attenuation correction writing time: %f secs.\n", del_t);
    
    return(SUCCESS);
}


/* single_sino_attn

      This subroutine generates and outputs the attenuation 
     correction data from an input TX sinogram data set for a single axis. 

*/

int single_sino_attn(pHist_Data phist_data, pData_Info pattn_info)
{
    int i, j, k, Errflg, itmp, itmpA, cpr_d2, nprojs, nangs, sino_size;
    int cnts, nSegs;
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
    
    float frmin, frmax, decay_factor, bl_tmp[MAX_PROJECTIONS], tx_tmp[MAX_PROJECTIONS];
    float num_crys_per_blk, rtmp, rtmpA, rtmpB, sc_frmin, sc_frmax;
    float blscale, txscale, *scatter_profile=NULL, *scatter=NULL;
    float *tx_sino=NULL, *blank=NULL;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL, *attn=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    
    double del_t, del_scan;
    time_t t0, t1, txscan_tm, blank_tm;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &pattn_info->main_hdr;
    psub_hdr = &pattn_info->sub_hdr;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
    sprintf(ErrBuf, "Nprojs: %d  nangs: %d   sino_size: %d   planes: %d.", 
            nprojs, nangs, sino_size, _tot_Z);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    /* Number of crystals per block */
    num_crys_per_blk = (float) (_axial_crys_per_blk * _trans_crys_per_blk);
    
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
    
    /* Get pointer to starting sino */
    cur_sino = sino;
     
    /* Calculate the attenuation factors using the "blank" and 
       assuming, for now, that the activity AND the histogramming 
       method for the "blank" and the transmission are the same. */ 
    
    /* Read "blank" as "floats" and "atten" is "floats" */ 
    sprintf(ErrBuf, "Calculating atten factors %4d.    ", _frame_count);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Copy current input TX subheader to attn subheader */
    ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, psub_hdr);
    if (ErrStr != NULL) {
      sprintf(ErrBuf, "Error copying TX subheader to atten subheader.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
      fprintf(stderr, "%s\n", ErrStr);
      return(FAILURE);
    }
    /* Data file pointer */
    Update_Data_Pointer(pattn_info);
    /* Calculate the scale factor, apply to attn BEFORE checking for <1.0. 
         Stored scale factor is 1.0 */
    psub_hdr->scale_factor = 1.0;
    decay_factor = 1.0F;
    // DFN 07/30/04 Find and apply decay correction from TX to blank scans (or vice versa)
    if (_lambda != 0.0) {
      /* Get TX scan start time */
      ErrStr = Date_strtotime_t(pmain_hdr->scan_time, &txscan_tm);
      if (ErrStr == NULL) {     /* ONLY do if no errors */
        /* Get blank scan start time */
        ErrStr = Date_strtotime_t(_pblank_info->main_hdr.scan_time, &blank_tm);
        if (ErrStr == NULL) {     /* ONLY do if no errors */
          /* First, assume that TX scan was AFTER blank */
          del_scan = difftime(txscan_tm, blank_tm);
          if (del_scan >= (double) 0.0F) {
            /* Calculate "global" correction back to blank time */
            decay_factor *= (float) exp(_lambda * del_scan);
          } else {
            /* Nope, TX scan was BEFORE blank */
            del_scan = difftime(blank_tm, txscan_tm);
            if (del_scan >= (double) 0.0F) {
              /* Calculate "global" correction back to TX time */
              decay_factor = (decay_factor / (float) exp(_lambda * del_scan));
            }
          }
        }
      }
    }
    /* Check for output TX scatter correction file */
    if (_tx_scatter_file) {
      /* Copy current input TX subheader to attn subheader */
      ErrStr = Sub_Hdr_Copy(&pattn_info->sub_hdr, &_pscat_info->sub_hdr);
      if (ErrStr != NULL) {
        sprintf(ErrBuf, "Error copying atten subheader to TX scatter subheader.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        return(FAILURE);
      }
      /* Data file pointer */
      Update_Data_Pointer(_pscat_info);
      /* Calculate the scale factor, apply to attn BEFORE checking for <1.0. 
           Stored scale factor is 1.0 */
      _pscat_info->sub_hdr.scale_factor = 1.0;
    }
    blscale = (_pblank_info->sub_hdr.scale_factor / 
                               _pblank_info->sub_hdr.frame_duration);
    txscale = ((_plist_info->sub_hdr.scale_factor * decay_factor) / 
                               psub_hdr->frame_duration);
    
    // DFN 08/10/04  Added support for a cont. bed motion TX scan
    if (_bed_motion == Cont_Bed_Motion) {
      /* Clear a temporary sinogram */
      fzero(attn, sino_size);
      /* Assume that it's ALWAYS SSRB only */
      for (i = 0; i < _pblank_info->main_hdr.z_dim; i++) {
        /* First read the current blank sinogram */
        rtn_cnt = Data_Read(_pblank_info, (char *) blank, 
                            PROC_FLOAT, sino_size);
        if (rtn_cnt != sino_size) {     /* Check for errors */
          ErrStr = Data_Error(_pblank_info);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Add "plane" blank to cont. bed motion "equivalent" */
        for (j = 0; j < sino_size; j++) {
          attn[j] += blank[j];
        }
      }
      /* Store "total" blank for use later - apply scaling */
      for (j = 0; j < sino_size; j++) {
        blank[j] = (blscale * attn[j] / (float) _pblank_info->main_hdr.z_dim);
      }
      /* Clear temporary sinogram, just to be sure */
      fzero(attn, sino_size);
    } else {
      /* Point to the blank array */
      blank = phist_data->blank;
      /* Read in ALL of the blank and TX */
      for (i = 0; i < _tot_Z; i++) {
        /* First read the current blank sinogram */
        rtn_cnt = Data_Read(_pblank_info, (char *) blank, 
                            PROC_FLOAT, sino_size);
        if (rtn_cnt != sino_size) {     /* Check for errors */
          ErrStr = Data_Error(_pblank_info);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Scale blank to account for scan time differences, etc. */
        for (j = 0; j < sino_size; j++) {
          blank[j] *= blscale;
        }
        /* Increment pointer */
        blank += sino_size;
      }
    }
    /* Point to the atten array */
    attn = phist_data->attn;
    /* Read in ALL of the blank and TX */
    for (i = 0; i < _tot_Z; i++) {
      /* First read the current TX sinogram */
      rtn_cnt = Data_Read(_plist_info, (char *) attn, 
                          PROC_FLOAT, sino_size);
      if (rtn_cnt != sino_size) {     /* Check for errors */
        ErrStr = Data_Error(_plist_info);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        return(FAILURE);
      }
      /* Scale TX to account for scan time differences, etc. */
      for (j = 0; j < sino_size; j++) {
        attn[j] *= txscale;
      }
      /* Increment pointers */
      attn += sino_size;
    }
    /* Point to the atten and blank arrays */
    attn = phist_data->attn;
    blank = phist_data->blank;
    // DFN 09/21/04 Added support for convolving in 3D AND along crystal direction
    if (TRUE) {
      for (i = 0; i < _tot_Z; i++) {
        Errflg = smooth_crystal(&attn[i * sino_size]);
        if (Errflg) return(FAILURE);
      }
      ErrStr = convolve_3D(attn, attn, nprojs, nangs, _tot_Z, 
                           BoxCar, NoConvType, BoxCar, -1, -1, -1);
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        return(FAILURE);
      }
      if (_bed_motion != Cont_Bed_Motion) {
        for (i = 0; i < _tot_Z; i++) {
          Errflg = smooth_crystal(&blank[i * sino_size]);
          if (Errflg) return(FAILURE);
        }
        ErrStr = convolve_3D(blank, blank, nprojs, nangs, _tot_Z, 
                             BoxCar, NoConvType, BoxCar, -1, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }   /* End of "crystal/convolve" correction */
    /* Do the big block thing - first in projections, then in Z */
    if (FALSE) {
      for (i = 0; i < _tot_Z; i++) {
        itmp = i * sino_size;
        for (j = 0; j < nangs; j++) {
          itmpA = itmp + (j * nprojs);
          if ((j % 2) == 0) {
            for (k = 0; k < nprojs; k += 2) {
              rtmp = attn[itmpA + k] + attn[itmpA + k + 1];
              attn[itmpA + k] = rtmp;
              attn[itmpA + k + 1] = rtmp;
              rtmp = blank[itmpA + k] +blank[itmpA + k + 1];
              blank[itmpA + k] = rtmp;
              blank[itmpA + k + 1] = rtmp;
            }
          } else {
            attn[itmpA] *= 2.0F;
            attn[itmpA + nprojs - 1] *= 2.0F;
            blank[itmpA] *= 2.0F;
            blank[itmpA + nprojs - 1] *= 2.0F;
            for (k = 1; k < nprojs; k += 2) {
              rtmp = attn[itmpA + k] + attn[itmpA + k + 1];
              attn[itmpA + k] = rtmp;
              attn[itmpA + k + 1] = rtmp;
              rtmp = blank[itmpA + k] + blank[itmpA + k + 1];
              blank[itmpA + k] = rtmp;
              blank[itmpA + k + 1] = rtmp;
            }
          }
        }
      }
      /* Now do a "convolve" */
      ErrStr = convolve_3D(attn, attn, nprojs, nangs, _tot_Z, 
                           NoConvType, NoConvType, BoxCar, -1, -1, -1);
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        return(FAILURE);
      }
      if (_bed_motion != Cont_Bed_Motion) {
        ErrStr = convolve_3D(blank, blank, nprojs, nangs, _tot_Z, 
                             NoConvType, NoConvType, BoxCar, -1, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }   /* End of "big block" correction */
    /* Do a "deadtime" correction based on the counts in the blank vs TX */
    if (_deadtime_type) {
      for (i = 0; i < _tot_Z; i++) {
        itmp = i * sino_size;
        for (j = 0; j < sino_size; j++) {
          itmpA = itmp + j;
          /* Get deadtime correction for blank and TX */
          //rtmp = ((float) _tot_Z * (float) sino_size) / 2.0F;
          /* Get rate per block */
          rtmp = num_crys_per_blk * blank[itmpA];
          rtmpA = (rtmp / (1.0F - (rtmp * _system_deadtime))) / num_crys_per_blk;
          blank[itmpA] = rtmpA;
          rtmp = num_crys_per_blk * attn[itmpA];
          rtmpB = (rtmp / (1.0F - (rtmp * _system_deadtime))) / num_crys_per_blk;
          attn[itmpA] = rtmpB;
          //rtmpB = attn[itmpA] / (1.0F - (rtmp * attn[itmpA] * _system_deadtime));
          //if (rtmpB > 0.0F) rtmp = rtmpA / rtmpB;
          //else rtmp = 1.0F;
          //rtmpA = (blank[itmpA] - attn[itmpA]) * (10000.0F * _system_deadtime);
          //rtmpA = (blank[itmpA] - attn[itmpA]) * (-3.21F);
          //rtmp = (float) exp(rtmpA);
          /* "Correct" blank for the "ratio" */
          //blank[itmpA] *= rtmp;
          //blank[itmpA] = rtmpA;
          //attn[itmpA] = rtmpB;
        }
      }
    }       /* End of "deadtime" correction based on the counts in the blank vs TX */
    /* Get the "total" projections for blank/TX and test for DC offset */
    if (FALSE) {
      fzero(bl_tmp, MAX_PROJECTIONS);
      fzero(tx_tmp, MAX_PROJECTIONS);
      cnts = 0;
      rtmpA = 0.0F;
      rtmpB = 0.0F;
      for (i = 0; i < _tot_Z; i++) {
        itmp = i * sino_size;
        for (j = 0; j < nangs; j++) {
          itmpA = itmp + (j * nprojs);
          for (k = 0; k < nprojs; k++) {
            bl_tmp[k] += blank[itmpA + k];
            tx_tmp[k] += attn[itmpA + k];
            if (_block_mask[i] == 1.0F) {
              if ((attn[itmpA + k] > blank[itmpA + k]) && 
                  (attn[itmpA + k] > 0.0F) && (blank[itmpA + k] > 0.0F)) {
                rtmpA += attn[itmpA + k];
                rtmpB += blank[itmpA + k];
                cnts++;
              }
            }
          }
        }
      }
      /* Find regions of "bad" atten */
      /*
      cnts = 0;
      rtmp = 0.0F;
      for (i = 0; i < nprojs; i++) {
        if (_block_mask[i] == 1.0F) {
          //if (tx_tmp[i] > bl_tmp[i]) {
          if ((tx_tmp[i] > bl_tmp[i]) && (tx_tmp[i] > 0.0F) && (bl_tmp[i] > 0.0F)) {
            //rtmp += (tx_tmp[i] - bl_tmp[i]);
            //rtmp += (bl_tmp[i] / tx_tmp[i]);
            //rtmp += (tx_tmp[i] / bl_tmp[i]);
            rtmpA += tx_tmp[i];
            rtmpB += bl_tmp[i];
            cnts++;
          }
        }
      }
      */
      /* Take away the DC offset or scale it */
      if (cnts > 0) {
        rtmp = ((rtmpA - rtmpB) / (float) cnts);
        //rtmp = (((rtmpA - rtmpB) / (float) itmp) / ((float) (_tot_Z * nangs)));
        //rtmp = ((rtmp / (float) itmp) / ((float) (_tot_Z * nangs)));
        //rtmp = (rtmp / (float) itmp);
        //rtmp = (rtmpB / rtmpA);
        sprintf(ErrBuf, "Scaling atten by %f with average TX %f and blank %f.", 
                        rtmp, (rtmpA / (float) cnts), (rtmpB / (float) cnts));
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
        if (rtmp > 0.0F) {
          //rtmp = 1.0F / (1.0F + ((float) log((double) rtmp) / (float) log(2.0F)));
          for (i = 0; i < _tot_Z; i++) {
            itmp = i * sino_size;
            for (j = 0; j < sino_size; j++) {
              attn[itmp + j] -= rtmp;
              //attn[itmp + j] *= rtmp;
            }
          }
        }
      }
    }       /* End of DC offset correction */
    //
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      /* Point to the atten and blank arrays */
      attn = phist_data->attn;
      blank = phist_data->blank;
      frmin = LARGEF;                      /* Minimum value in frame */
      frmax = NLARGEF;                     /* Maximum value in frame */
      sc_frmin = LARGEF;                   /* Minimum value in TX scatter frame */
      sc_frmax = NLARGEF;                  /* Maximum value in TX scatter frame */
      for (j = 0; j < _tot_Z; j++) {
        /* Get array for processing */
        for (k = 0; k < sino_size; k++) {
          fsino[k] = attn[k];
        }
        /* Now calculate the attenuation correction factors */
        Errflg = generate_attn(fsino, blank, attn, scatter);
        if (Errflg) {
          fprintf(stdout, "Error during generation of atten data.\n");
          return(FAILURE);
        }
        /* Check for output TX scatter correction file */
        if (_tx_scatter_file) {
          /* Check for min and max in this plane */
          for (k = 0; k < sino_size; k++) {
            if (scatter[k] < sc_frmin) sc_frmin = scatter[k];     /* Minimum? */
            if (scatter[k] > sc_frmax) sc_frmax = scatter[k];     /* Maximum? */
          }
        }
        
        /* Check for min and max in this plane */
        for (k = 0; k < sino_size; k++) {
          if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
          if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
        }
        /* Check for single axis */
        if (_nAxes == 1) {
          if (_Smooth_Iters < 1) {
            /* Output each "float" atten sinogram */
            ErrStr = Data_Write(pattn_info, (char *) attn, 
                                PROC_FLOAT, (unsigned int) sino_size);
            if (ErrStr != NULL) {
              return(FAILURE);
            }
          }
          /* Increment pointers */
          attn += sino_size;
          if (_bed_motion != Cont_Bed_Motion) blank += sino_size;
        } else {
          /* Output each "float" atten sinogram */
          ErrStr = Data_Write(pattn_info, (char *) attn, 
                              PROC_FLOAT, (unsigned int) sino_size);
          if (ErrStr != NULL) {
            return(FAILURE);
          }
        }
      }
      /* Check for smoothing... */
      if (_Smooth_Iters > 0) {
        if (_verbose) fprintf(stdout, "Threshold smoothing atten data.\n");
        Errflg = smooth_attn(phist_data);
        if (Errflg) {
          sprintf(ErrBuf, "Error during threshold smoothing of atten data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          return(FAILURE);
        }
        if (_verbose) fprintf(stdout, "Output smoothed atten data.\n");
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        /* Point to the float atten array */
        attn = phist_data->attn;
        for (j = 0; j < _tot_Z; j++) {
          /* Check for min and max in this plane */
          for (k = 0; k < sino_size; k++) {
            if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
            if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
          }
          /* Output each "float" atten sinogram */
          ErrStr = Data_Write(pattn_info, (char *) attn, 
                              PROC_FLOAT, (unsigned int) sino_size);
          if (ErrStr != NULL) {
            return(FAILURE);
          }
          attn += sino_size;
        }
      }
      psub_hdr->minimum = frmin / _randoms_scale_factor;             /* Minimum value in frame */
      psub_hdr->maximum = frmax / _randoms_scale_factor;             /* Maximum value in frame */
      if (_verbose) fprintf(stdout, "Output frame header.\n");
      /* "frame" done, so update "header" */
      ErrStr = Frame_End(pattn_info, 
                         _input_frame, _input_event, _input_gate, _input_bed);
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        return(FAILURE);
      }
      
      /* Check for output TX scatter correction */
      if (_tx_scatter_file) {
        _pscat_info->sub_hdr.minimum = sc_frmin;             /* Minimum value in frame */
        _pscat_info->sub_hdr.maximum = sc_frmax;             /* Maximum value in frame */
        if (_verbose) fprintf(stdout, "Output frame header.\n");
        /* "frame" done, so update "header" */
        ErrStr = Frame_End(_pscat_info, 
                           _input_frame, _input_event, _input_gate, _input_bed);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }

    _frame_count++;                   /* Increment frame count */
    
    /* Get time for writing attenuation correction */
    time(&t1);
    del_t = difftime(t1, t0);
    //fprintf(stdout, " Attenuation correction writing time: %f secs.\n", del_t);
    
    return(SUCCESS);
}


/* output_attn

      This subroutine generates and outputs the attenuation 
     correction data from the internally histogrammed listmode data. 

*/

int output_attn(pHist_Data phist_data, pData_Info pattn_info)
{
    int i, j, k, l, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size;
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
    int *sino=NULL, *off_wind=NULL, *cur_sino=NULL, *cur_off_wind=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    int *tmp_scat=NULL, *tmp_scat_dels=NULL;
    
    float rtmp, stmp, savg, frmin, frmax;
    float frscale, txscale, sc_frmin, sc_frmax, decay_factor, gating_factor;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL, *scatter_profile=NULL, *scatter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    
    double del_t, del_scan;
    time_t t0, t1, txscan_tm, blank_tm;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &pattn_info->main_hdr;
    psub_hdr = &pattn_info->sub_hdr;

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
    off_wind = phist_data->off_wind; /* Integer "off window" sinogram for TX scatter */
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
        local_events[1] = TRUES;        /*   "really" not used */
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
    
    /* Get pointer to starting sino */
    cur_sino = sino;
     
    /* Calculate the attenuation factors using the "blank" and 
       assuming, for now, that the activity AND the histogramming 
       method for the "blank" and the transmission are the same. */ 
    
    /* Read "blank" as "floats" and assume "atten" is "floats" */
    sprintf(ErrBuf, "Calculating atten factors %4d at time %8.1f secs.                               ", 
                       _frame_count, ((float) _elapsed_time / _time_ticks));
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Set subheader to current values */
    /* Data file pointer */
    Update_Data_Pointer(pattn_info);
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
      // DFN 07/30/04 Find and apply decay correction from TX to blank scans (or vice versa)
      /* Get TX scan start time */
      ErrStr = Date_strtotime_t(pmain_hdr->scan_time, &txscan_tm);
      if (ErrStr == NULL) {     /* ONLY do if no errors */
        /* Get blank scan start time */
        ErrStr = Date_strtotime_t(_pblank_info->main_hdr.scan_time, &blank_tm);
        if (ErrStr == NULL) {     /* ONLY do if no errors */
          /* First, assume that TX scan was AFTER blank */
          del_scan = difftime(txscan_tm, blank_tm);
          if (del_scan >= (double) 0.0F) {
            /* Calculate "global" correction back to blank time */
            decay_factor *= (float) exp(_lambda * del_scan);
          } else {
            /* Nope, TX scan was BEFORE blank */
            del_scan = difftime(blank_tm, txscan_tm);
            if (del_scan >= (double) 0.0F) {
              /* Calculate "global" correction back to TX time */
              decay_factor = (decay_factor / (float) exp(_lambda * del_scan));
            }
          }
        }
      }
    } else {
      decay_factor = 1.0F;
      psub_hdr->decay_correction = 1.0F;
    }
    /* Calculate the scale factor, apply to attn BEFORE checking for <1.0. 
         Stored scale factor is 1.0 */
    psub_hdr->scale_factor = 1.0;
    /* Check for output TX scatter correction file */
    if (_tx_scatter_file) {
      /* Copy current input TX subheader to attn subheader */
      ErrStr = Sub_Hdr_Copy(&pattn_info->sub_hdr, &_pscat_info->sub_hdr);
      if (ErrStr != NULL) {
        sprintf(ErrBuf, "Error copying atten subheader to TX scatter subheader.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE);
      }
      /* Data file pointer */
      Update_Data_Pointer(_pscat_info);
      /* Calculate the scale factor, apply to attn BEFORE checking for <1.0. 
           Stored scale factor is 1.0 */
      _pscat_info->sub_hdr.scale_factor = 1.0;
    }
    // DFN 07/29/04 Adjust scale factor by "gating" bins for "calibration" AND decay correction
    /* DFN 05/29/03 Modified to multiply both scale factors
    frscale = (_pblank_info->sub_hdr.scale_factor / 
                               _plist_info->sub_hdr.scale_factor) * 
                             (psub_hdr->frame_duration / 
                               _pblank_info->sub_hdr.frame_duration);
    */
    frscale = _pblank_info->sub_hdr.scale_factor /  
                               _pblank_info->sub_hdr.frame_duration;
    txscale = (_plist_info->sub_hdr.scale_factor * decay_factor * gating_factor) /  
                             (psub_hdr->frame_duration * _randoms_scale_factor);
    // DFN 08/26/04 Adjust scale factor if a "dwell" corrected dataset
    if (_acq_mode != ACQ_COIN) {
      txscale = (txscale / DWELL_FACTOR);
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
      /* Check for deadtime correction - singles SHOULD be available */
      /* Check for global estimate */
      if ((_deadtime_type == GlobalSinglesEst) && (_acq_mode != ACQ_SINGLES)) {
        /* Global estimate is based on delays and CFDs in coincidence mode ONLY */
        /* Compute deadtime correction using non-paralyzable model */
        psub_hdr->deadtime_correction = Calc_Global_Deadtime_Correction(pmain_hdr, psub_hdr);
        /* Deadtime correction should always be >= 1.0 */
        if (psub_hdr->deadtime_correction < 1.0F) psub_hdr->deadtime_correction = 1.0F;
        /* Put deadtime correction into current scale factor */
        txscale = (txscale * psub_hdr->deadtime_correction);
      }
    } else {
      /* Set number of singles rates in array to "0" */
      pmain_hdr->number_of_singles = 0;
      psub_hdr->number_of_singles = 0;
    }
    /* Invert frame scale factor for application BEFORE inversion of attn values */
    //if (frscale != 0.0) frscale = (1.0 / frscale);
    
    // DFN 08/10/04  Added support for a cont. bed motion TX scan
    if (_bed_motion == Cont_Bed_Motion) {
      /* Clear a temporary sinogram */
      fzero(attn, sino_size);
      /* Assume that it's ALWAYS SSRB only */
      for (i = 0; i < _pblank_info->main_hdr.z_dim; i++) {
        /* First read the current blank sinogram */
        rtn_cnt = Data_Read(_pblank_info, (char *) blank, 
                            PROC_FLOAT, sino_size);
        if (rtn_cnt != sino_size) {     /* Check for errors */
          ErrStr = Data_Error(_pblank_info);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Add "plane" blank to cont. bed motion "equivalent" */
        for (j = 0; j < sino_size; j++) {
          attn[j] += blank[j];
        }
      }
      /* Store "total" blank for use later */
      for (j = 0; j < sino_size; j++) {
        blank[j] = (frscale * attn[j] / (float) _pblank_info->main_hdr.z_dim);
      }
      /* Clear temporary sinogram, just to be sure */
      fzero(attn, sino_size);
    }
    
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      /* Point to the float atten array */
      attn = phist_data->attn;
      /* Check for singles and CMS deadtime correction */
      if (_singles_present && (_deadtime_type == SinglesEst) && (_acq_mode != ACQ_SINGLES)) {
        Errflg = create_CMS_deadtime(phist_data);
        if (Errflg) {
          sprintf(ErrBuf, "Error in creating estimated delays.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          return(FAILURE);
        }
        /* Get temporary pointer to deadtime estimated delays */
        dead_ptr = deadtime_delays;
        /* Clear average deadtime */
        savg = 0.0;
      }
      frmin = LARGEF;                      /* Minimum value in frame */
      frmax = NLARGEF;                     /* Maximum value in frame */
      sc_frmin = LARGEF;                   /* Minimum value in TX scatter frame */
      sc_frmax = NLARGEF;                  /* Maximum value in TX scatter frame */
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
        /* Check for scatter correction of windowed TX */
        if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
          /* Get pointer to scatter prompts sinogram */
          tmp_scat = &off_wind[(((i * num_sinos) * _tot_Z) + j) * 
                          sino_size];
          /* Get pointer to delays sinogram */
          tmp_scat_dels = &tmp_scat[delay_offset];
          /* Check for delays subtraction */
          if ((_delays_usage == SUBTRACT_DELAYS) && !_limited_memory) {
            for (k = 0; k < sino_size; k++) {
              /* Get "scatter" (scatter_prompts - scatter_delays) */
              scatter[k] = ((float) (tmp_scat[k] - tmp_scat_dels[k]) * (txscale / 2.0F));
            }
          } else {
            for (k = 0; k < sino_size; k++) {
              /* Get "prompts": prompts - scatter_prompts */
              /* Get "scatter" (scatter_prompts - scatter_delays) */
              scatter[k] = ((float) tmp_scat[k] * (txscale / 2.0F));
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
        // DFN 08/10/04  Added support for a cont. bed motion TX scan
        /* Skip reading blank if cont. bed motion TX scan */
        if (_bed_motion != Cont_Bed_Motion) {
          /* First read the current blank sinogram */
          rtn_cnt = Data_Read(_pblank_info, (char *) blank, 
                              PROC_FLOAT, sino_size);
          if (rtn_cnt != sino_size) {     /* Check for errors */
            ErrStr = Data_Error(_pblank_info);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          }
        }
        /* Get pointer to current prompt sinogram */
        tmp_ptr = &sino[(((i * num_sinos) * _tot_Z) + j) * 
                           sino_size];
        /* Scale blank to account for scan time differences, etc. and convert 
             "int" TX sinogram into a "float" sinogram */
        for (k = 0; k < sino_size; k++) {
          if (_bed_motion != Cont_Bed_Motion) blank[k] *= frscale;
          fsino[k] = ((float) tmp_ptr[k] * txscale);
        }
        // DFN 08/27/04  Added support for a "big" block equivalent "smoothing"
        /*
        ErrStr = convolve_2D_5w(fsino, fsino, nprojs, nangs, BoxCar, NoConvType, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        ErrStr = convolve_2D(fsino, fsino, nprojs, nangs, NoConvType, BoxCar, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        ErrStr = convolve_2D_5w(blank, blank, nprojs, nangs, BoxCar, NoConvType, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        ErrStr = convolve_2D(blank, blank, nprojs, nangs, NoConvType, BoxCar, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        */
        ErrStr = convolve_2D(fsino, fsino, nprojs, nangs, BoxCar, BoxCar, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        ErrStr = convolve_2D(blank, blank, nprojs, nangs, BoxCar, BoxCar, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Now calculate the attenuation correction factors */
        Errflg = generate_attn(fsino, blank, attn, scatter);
        if (Errflg) {
          sprintf(ErrBuf, "Error during generation of atten data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          return(FAILURE);
        }
        
        /* Check for no smoothing... */
        if ((_Smooth_Iters < 1) && !((_nAxes == 1) && (_debug & DEBUG_BIG_BLOCK))) {
          /* Check for min and max in this plane */
          for (k = 0; k < sino_size; k++) {
            if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
            if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
          }
          /* Output each "float" atten sinogram */
          ErrStr = Data_Write(pattn_info, (char *) attn, 
                              PROC_FLOAT, (unsigned int) sino_size);
          /* Output each prompt sinogram */
          //ErrStr = Data_Write(pattn_info, (char *) fsino, 
          //                    PROC_FLOAT, (unsigned int) sino_size);
          if (ErrStr != NULL) {
            return(FAILURE);
          }
        } else {
          attn += sino_size;
        }
      }
      // DFN 08/16/04  Added support for "big" block smoothing
      if ((_nAxes == 1) && (_debug & DEBUG_ATTN_BIG_BLOCK)) {
        /* Point to the float atten array */
        attn = phist_data->attn;
        /* Essentially NO least significant bit ("half" the number of crystals) */
        /*   The "alternating" is every other bin, every other plane */
        /* Fill the "even" planes up first */
        for (j = 0; j < _tot_Z; j += 2) {
          /* Get pointer to prompts sinogram */
          ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z) + j) * 
                          sino_size];
          for (k = 0; k < nangs; k += 2) {
            /* Get 2 "rows" */
            for (l = 0; l < nprojs; l++) {
              ftmp_ptr[(k * nprojs) + l] += ftmp_ptr[((k + 1) * nprojs) + l];
            }
            /* Interpolate "missing" ones */
            for (l = 1; l < (nprojs - 1); l += 2) {
              ftmp_ptr[(k * nprojs) + l] = (ftmp_ptr[(k * nprojs) + (l - 1)] + ftmp_ptr[(k * nprojs) + (l + 1)]) / 2.0F;
            }
            /*   and the "end" one */
            ftmp_ptr[(k * nprojs) + (nprojs - 1)] = ftmp_ptr[(k * nprojs) + (nprojs - 2)];
          }
          /* Interpolate the "intermediate" rows */
          for (k = 1; k < (nangs - 1); k += 2) {
            for (l = 0; l < nprojs; l++) {
              ftmp_ptr[(k * nprojs) + l] = (ftmp_ptr[((k - 1) * nprojs) + l] + ftmp_ptr[((k + 1) * nprojs) + l]) / 2.0F;
            }
          }
          /*   and the "end" angle */
          k = (nangs - 1);
          for (l = 1; l < nprojs; l++) {
            ftmp_ptr[(k * nprojs) + l] = (ftmp_ptr[((k - 1) * nprojs) + l] + ftmp_ptr[nprojs - l]) / 2.0F;
          }
          /*     and the "first" projection */
          ftmp_ptr[(k * nprojs)] = (ftmp_ptr[((k - 1) * nprojs)] + ftmp_ptr[(k * nprojs) + 1]) / 2.0F;
        }
        /* "Shift" planes to account for "combining" */
        for (j = 0; j < (_tot_Z - 1); j += 2) {
          /* Get pointer to prompts sinogram */
          ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z) + j) * sino_size];
          fcopy(ftmp_ptr, &ftmp_ptr[sino_size], sino_size);
        }
        /* Extrapolate the "first" plane */
        /* Get pointer to prompts sinogram */
        ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z)) * sino_size];
        for (k = 0; k < sino_size; k++) {
          rtmp = (float) ftmp_ptr[k] - (((float) ftmp_ptr[(2 * sino_size) + k] - ftmp_ptr[k]) / 2.0F);
          ftmp_ptr[k] = rtmp;
        }
        /* Extrapolate the "last" plane */
        /* Get pointer to prompts sinogram */
        ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z) + (_tot_Z - 4)) * sino_size];
        for (k = 0; k < sino_size; k++) {
          rtmp = (float) ftmp_ptr[(2 * sino_size) + k] + 
                         (((float) ftmp_ptr[(2 * sino_size) + k] - ftmp_ptr[k]) / 2.0F);
          ftmp_ptr[(3 * sino_size) + k] = rtmp;
        }
        /* Interpolate the remaining "odd" planes */
        for (j = 1; j < (_tot_Z - 2); j += 2) {
          /* Get pointer to prompts sinogram */
          ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z) + j) * sino_size];
          for (k = 0; k < sino_size; k++) {
            ftmp_ptr[sino_size + k] = (ftmp_ptr[k] + ftmp_ptr[(2 * sino_size) + k]) / 2;
          }
        }
        /* Check for no smoothing and output data */
        if (_Smooth_Iters < 1) {
          if (_verbose) fprintf(stdout, "Output atten data.\n");
          frmin = LARGEF;                      /* Minimum value in frame */
          frmax = NLARGEF;                     /* Maximum value in frame */
          /* Point to the float atten array */
          attn = phist_data->attn;
          for (j = 0; j < _tot_Z; j++) {
            /* Check for min and max in this plane */
            for (k = 0; k < sino_size; k++) {
              if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
              if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
            }
            /* Output each "float" atten sinogram */
            ErrStr = Data_Write(pattn_info, (char *) attn, 
                                PROC_FLOAT, (unsigned int) sino_size);
            if (ErrStr != NULL) {
              return(FAILURE);
            }
            attn += sino_size;
          }
        }
      }
      /* Check for smoothing... */
      if (_Smooth_Iters > 0) {
        if (_verbose) fprintf(stdout, "Threshold smoothing atten data.\n");
        Errflg = smooth_attn(phist_data);
        if (Errflg) {
          sprintf(ErrBuf, "Error during threshold smoothing of atten data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          return(FAILURE);
        }
        if (_verbose) fprintf(stdout, "Output smoothed atten data.\n");
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        /* Point to the float atten array */
        attn = phist_data->attn;
        for (j = 0; j < _tot_Z; j++) {
          /* Check for min and max in this plane */
          for (k = 0; k < sino_size; k++) {
            if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
            if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
          }
          /* Output each "float" atten sinogram */
          ErrStr = Data_Write(pattn_info, (char *) attn, 
                              PROC_FLOAT, (unsigned int) sino_size);
          if (ErrStr != NULL) {
            return(FAILURE);
          }
          attn += sino_size;
        }
      }
      psub_hdr->minimum = frmin / _randoms_scale_factor;             /* Minimum value in frame */
      psub_hdr->maximum = frmax / _randoms_scale_factor;             /* Maximum value in frame */
      if (_verbose) fprintf(stdout, "Output frame header.\n");
      // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
      /* "frame" done, so update "header" */
      ErrStr = Frame_End(pattn_info, 
                         _frame_count, local_events[0], _output_gating_bin, _bed);
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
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
      
      /* Check for output TX scatter correction */
      if (_tx_scatter_file) {
        _pscat_info->sub_hdr.minimum = sc_frmin;             /* Minimum value in frame */
        _pscat_info->sub_hdr.maximum = sc_frmax;             /* Maximum value in frame */
        if (_verbose) fprintf(stdout, "Output frame header.\n");
        /* "frame" done, so update "header" */
        ErrStr = Frame_End(_pscat_info, 
                           _input_frame, _input_event, _input_gate, _input_bed);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
        
      /* Output average deadtime correction */
      if (_verbose && _singles_present && (_deadtime_type == SinglesEst)) {
        /* Compute average deadtime correction factor */
        savg = (savg / (float) tot_sino_size);
        sprintf(ErrBuf, "Average singles-based deadtime correction: %f.", savg);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
      }
        
      /* Check for output of delays sinogram */
      if ((_delays_usage == SEPARATE_DELAYS) || (_delays_usage == SEPARATE_GENERATED_DELAYS)) {
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        sc_frmin = LARGEF;                   /* Minimum value in TX scatter frame */
        sc_frmax = NLARGEF;                  /* Maximum value in TX scatter frame */
        for (j = 0; j < _tot_Z; j++) {
          /* First read the current blank sinogram */
          rtn_cnt = Data_Read(_pblank_info, (char *) blank, 
                              PROC_FLOAT, sino_size);
          if (rtn_cnt != sino_size) {     /* Check for errors */
            ErrStr = Data_Error(_pblank_info);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          }
          /* Get pointer to delays sinogram */
          tmp_ptr = &sino[((((i * num_sinos) + 1) * _tot_Z) + j) * 
                             sino_size];
          /* Check for scatter correction of windowed TX */
          if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
            /* Get pointer to scatter delays sinogram */
            tmp_scat_dels = &off_wind[((((i * num_sinos) + 1) * _tot_Z) + j) * 
                                      sino_size];
          }
          /* Scale blank to account for scan time differences, etc. and convert 
               "int" TX sinogram into a "float" sinogram */
          for (k = 0; k < sino_size; k++) {
            /* Check for scatter correction of windowed TX */
            if (_tx_scatter_correct && (_acq_mode == ACQ_WINTXCOIN)) {
              scatter[k] = ((float) tmp_scat_dels[k] * (txscale / 2.0F));
            }
            blank[k] *= frscale;
            fsino[k] = ((float) tmp_ptr[k] * txscale);
          }
          /* Now calculate the attenuation correction factors */
          Errflg = generate_attn(fsino, blank, attn, scatter);
          if (Errflg) {
            sprintf(ErrBuf, "Error during generation of atten data.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s\n", ErrBuf);
            return(FAILURE);
          }
          
          /* Check for no smoothing... */
          if (_Smooth_Iters < 1) {
            /* Check for min and max in this plane */
            for (k = 0; k < sino_size; k++) {
              if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
              if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
            }
            /* Output each "float" atten sinogram */
            ErrStr = Data_Write(pattn_info, (char *) attn, 
                                PROC_FLOAT, (unsigned int) sino_size);
            if (ErrStr != NULL) {
              return(FAILURE);
            }
          } else {
            attn += sino_size;
          }
          /* Check for smoothing... */
          if (_Smooth_Iters > 0) {
            if (_verbose) fprintf(stdout, "Threshold smoothing atten data.\n");
            Errflg = smooth_attn(phist_data);
            if (Errflg) {
              sprintf(ErrBuf, "Error during threshold smoothing of atten data.");
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stdout, "%s\n", ErrBuf);
              return(FAILURE);
            }
            if (_verbose) fprintf(stdout, "Output smoothed delays atten data.\n");
            frmin = LARGEF;                      /* Minimum value in frame */
            frmax = NLARGEF;                     /* Maximum value in frame */
            /* Point to the float atten array */
            attn = phist_data->attn;
            for (j = 0; j < _tot_Z; j++) {
              /* Check for min and max in this plane */
              for (k = 0; k < sino_size; k++) {
                if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
                if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
              }
              /* Output each "float" atten sinogram */
              ErrStr = Data_Write(pattn_info, (char *) attn, 
                                  PROC_FLOAT, (unsigned int) sino_size);
              if (ErrStr != NULL) {
                return(FAILURE);
              }
              attn += sino_size;
            }
          }
        }
        psub_hdr->minimum = frmin / _randoms_scale_factor;             /* Minimum value in frame */
        psub_hdr->maximum = frmax / _randoms_scale_factor;             /* Maximum value in frame */
        // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
        /* "frame" done, so update "header" */
        ErrStr = Frame_End(pattn_info, 
                           _frame_count, local_events[1], _output_gating_bin, _bed);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      
        /* Check for output TX scatter correction */
        if (_tx_scatter_file) {
          _pscat_info->sub_hdr.minimum = sc_frmin;             /* Minimum value in frame */
          _pscat_info->sub_hdr.maximum = sc_frmax;             /* Maximum value in frame */
          if (_verbose) fprintf(stdout, "Output frame header.\n");
          /* "frame" done, so update "header" */
          ErrStr = Frame_End(_pscat_info, 
                             _input_frame, _input_event, _input_gate, _input_bed);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          }
        }
      }
    }

    
    /* Get time for writing attenuation correction */
    time(&t1);
    del_t = difftime(t1, t0);
    //fprintf(stdout, " Attenuation correction writing time: %f secs.\n", del_t);
    
    return(SUCCESS);
}


/* sino_attn

      This subroutine generates and outputs the attenuation 
     correction data from an input TX sinogram data set. 

*/

int sino_attn(pHist_Data phist_data, pData_Info pattn_info)
{
    int i, j, k, l, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size;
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
    
    float rtmp, frmin, frmax, decay_factor;
    float sc_frmin, sc_frmax;
    float blscale, txscale, *scatter_profile=NULL, *scatter=NULL;
    float *tx_sino=NULL, *blank=NULL;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL, *attn=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    
    double del_t, del_scan;
    time_t t0, t1, txscan_tm, blank_tm;
    
    char ErrBuf[STRLEN];
    char *ErrStr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &pattn_info->main_hdr;
    psub_hdr = &pattn_info->sub_hdr;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
    sprintf(ErrBuf, "Nprojs: %d  nangs: %d   sino_size: %d   planes: %d.", 
            nprojs, nangs, sino_size, _tot_Z);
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
    
    /* Get pointer to starting sino */
    cur_sino = sino;
     
    /* Calculate the attenuation factors using the "blank" and 
       assuming, for now, that the activity AND the histogramming 
       method for the "blank" and the transmission are the same. */ 
    
    /* Read "blank" as "floats" and "atten" is "floats" */ 
    sprintf(ErrBuf, "Calculating atten factors %4d.    ", _frame_count);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Copy current input TX subheader to attn subheader */
    ErrStr = Sub_Hdr_Copy(&_plist_info->sub_hdr, psub_hdr);
    if (ErrStr != NULL) {
      sprintf(ErrBuf, "Error copying TX subheader to atten subheader.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
      fprintf(stderr, "%s\n", ErrStr);
      return(FAILURE);
    }
    /* Data file pointer */
    Update_Data_Pointer(pattn_info);
    /* Calculate the scale factor, apply to attn BEFORE checking for <1.0. 
         Stored scale factor is 1.0 */
    psub_hdr->scale_factor = 1.0;
    decay_factor = 1.0F;
    // DFN 07/30/04 Find and apply decay correction from TX to blank scans (or vice versa)
    if (_lambda != 0.0) {
      /* Get TX scan start time */
      ErrStr = Date_strtotime_t(pmain_hdr->scan_time, &txscan_tm);
      if (ErrStr == NULL) {     /* ONLY do if no errors */
        /* Get blank scan start time */
        ErrStr = Date_strtotime_t(_pblank_info->main_hdr.scan_time, &blank_tm);
        if (ErrStr == NULL) {     /* ONLY do if no errors */
          /* First, assume that TX scan was AFTER blank */
          del_scan = difftime(txscan_tm, blank_tm);
          if (del_scan >= (double) 0.0F) {
            /* Calculate "global" correction back to blank time */
            decay_factor *= (float) exp(_lambda * del_scan);
          } else {
            /* Nope, TX scan was BEFORE blank */
            del_scan = difftime(blank_tm, txscan_tm);
            if (del_scan >= (double) 0.0F) {
              /* Calculate "global" correction back to TX time */
              decay_factor = (decay_factor / (float) exp(_lambda * del_scan));
            }
          }
        }
      }
    }
    /* Check for output TX scatter correction file */
    if (_tx_scatter_file) {
      /* Copy current input TX subheader to attn subheader */
      ErrStr = Sub_Hdr_Copy(&pattn_info->sub_hdr, &_pscat_info->sub_hdr);
      if (ErrStr != NULL) {
        sprintf(ErrBuf, "Error copying atten subheader to TX scatter subheader.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        return(FAILURE);
      }
      /* Data file pointer */
      Update_Data_Pointer(_pscat_info);
      /* Calculate the scale factor, apply to attn BEFORE checking for <1.0. 
           Stored scale factor is 1.0 */
      _pscat_info->sub_hdr.scale_factor = 1.0;
    }
    blscale = (_pblank_info->sub_hdr.scale_factor / 
                               _pblank_info->sub_hdr.frame_duration);
    txscale = ((_plist_info->sub_hdr.scale_factor * decay_factor) / 
                               psub_hdr->frame_duration);
    /* Invert frame scale factor for application BEFORE inversion of attn values */
    //if (frscale != 0.0) frscale = (1.0 / frscale);
    
    // DFN 08/10/04  Added support for a cont. bed motion TX scan
    if (_bed_motion == Cont_Bed_Motion) {
      /* Clear a temporary sinogram */
      fzero(attn, sino_size);
      /* Assume that it's ALWAYS SSRB only */
      for (i = 0; i < _pblank_info->main_hdr.z_dim; i++) {
        /* First read the current blank sinogram */
        rtn_cnt = Data_Read(_pblank_info, (char *) blank, 
                            PROC_FLOAT, sino_size);
        if (rtn_cnt != sino_size) {     /* Check for errors */
          ErrStr = Data_Error(_pblank_info);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Add "plane" blank to cont. bed motion "equivalent" */
        for (j = 0; j < sino_size; j++) {
          attn[j] += blank[j];
        }
      }
      /* Store "total" blank for use later - apply scaling */
      for (j = 0; j < sino_size; j++) {
        blank[j] = (blscale * attn[j] / (float) _pblank_info->main_hdr.z_dim);
      }
      /* Clear temporary sinogram, just to be sure */
      fzero(attn, sino_size);
    }
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      /* Point to the float atten array */
      attn = phist_data->attn;
      frmin = LARGEF;                      /* Minimum value in frame */
      frmax = NLARGEF;                     /* Maximum value in frame */
      sc_frmin = LARGEF;                   /* Minimum value in TX scatter frame */
      sc_frmax = NLARGEF;                  /* Maximum value in TX scatter frame */
      for (j = 0; j < _tot_Z; j++) {
        //fprintf(stdout, "Generating plane %d atten.\n", j);
        /* First read the current TX sinogram */
        rtn_cnt = Data_Read(_plist_info, (char *) fsino, 
                            PROC_FLOAT, sino_size);
        if (rtn_cnt != sino_size) {     /* Check for errors */
          ErrStr = Data_Error(_plist_info);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        // DFN 08/10/04  Added support for a cont. bed motion TX scan
        /* Skip reading blank if cont. bed motion TX scan */
        if (_bed_motion != Cont_Bed_Motion) {
          /* First read the current blank sinogram */
          rtn_cnt = Data_Read(_pblank_info, (char *) blank, 
                              PROC_FLOAT, sino_size);
          if (rtn_cnt != sino_size) {     /* Check for errors */
            ErrStr = Data_Error(_pblank_info);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            return(FAILURE);
          }
        }
        /* Scale blank to account for scan time differences, etc. and 
             scale TX to account for scan time differences, etc. */
        for (k = 0; k < sino_size; k++) {
          if (_bed_motion != Cont_Bed_Motion) blank[k] *= blscale;
          fsino[k] *= txscale;
        }
        // DFN 08/27/04  Added support for a "big" block equivalent "smoothing"
        /*
        ErrStr = convolve_2D_5w(fsino, fsino, nprojs, nangs, BoxCar, NoConvType, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        ErrStr = convolve_2D(fsino, fsino, nprojs, nangs, NoConvType, BoxCar, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        ErrStr = convolve_2D_5w(blank, blank, nprojs, nangs, BoxCar, NoConvType, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        ErrStr = convolve_2D(blank, blank, nprojs, nangs, NoConvType, BoxCar, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        */
        ErrStr = convolve_2D(fsino, fsino, nprojs, nangs, BoxCar, BoxCar, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        ErrStr = convolve_2D(blank, blank, nprojs, nangs, BoxCar, BoxCar, -1, -1);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
        /* Now calculate the attenuation correction factors */
        Errflg = generate_attn(fsino, blank, attn, scatter);
        if (Errflg) {
          fprintf(stdout, "Error during generation of atten data.\n");
          return(FAILURE);
        }
        /* Check for output TX scatter correction file */
        if (_tx_scatter_file) {
          /* Check for min and max in this plane */
          for (k = 0; k < sino_size; k++) {
            if (scatter[k] < sc_frmin) sc_frmin = scatter[k];     /* Minimum? */
            if (scatter[k] > sc_frmax) sc_frmax = scatter[k];     /* Maximum? */
          }
        }
        
        /* Check for min and max in this plane */
        for (k = 0; k < sino_size; k++) {
          if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
          if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
        }
        /* Check for no smoothing... */
        if ((_Smooth_Iters < 1) && !((_nAxes == 1) && 
             ((_debug & DEBUG_BIG_BLOCK) || (_debug & DEBUG_OUTPUT_BIG_BLOCK)))) {
          /* Output each "float" atten sinogram */
          ErrStr = Data_Write(pattn_info, (char *) attn, 
                              PROC_FLOAT, (unsigned int) sino_size);
          if (ErrStr != NULL) {
            return(FAILURE);
          }
        } else {
          attn += sino_size;
        }
      }
      // DFN 08/16/04  Added support for output for "big" block smoothing
      if ((_nAxes == 1) && (_debug & DEBUG_OUTPUT_BIG_BLOCK)) {
        /* Point to the float atten array */
        attn = phist_data->attn;
        /* Essentially NO least significant bit ("half" the number of crystals) */
        /*   The "alternating" is every other bin, every other plane */
        /* Output "only" the "big" block version */
        /* Eliminate the "odd" angles and projections */
        for (j = 0; j < _tot_Z; j += 2) {
          for (k = 0; k < nangs; k += 2) {
            /* Get pointer to angle */
            ftmp_ptr = &attn[((((i * num_sinos) * _tot_Z) + j) * 
                            sino_size) + (k * nprojs)];
            /* Copy the "valid" projections */
            for (l = 2; l < nprojs; l += 2) {
              ftmp_ptr[l / 2] = ftmp_ptr[l];
            }
          }
          for (k = 2; k < nangs; k += 2) {
            /* Get pointer to angle */
            ftmp_ptr = &attn[((((i * num_sinos) * _tot_Z) + j) * 
                            sino_size) + ((k / 2) * (nprojs / 2))];
            /* Copy the "valid" angles */
            fcopy(&attn[((((i * num_sinos) * _tot_Z) + j) * sino_size) + (k * nprojs)], ftmp_ptr, (nprojs / 2));
          }
        }
        /* Eliminate the "odd" planes */
        for (j = 2; j < _tot_Z; j += 2) {
          /* Get pointer to sinogram */
          ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z) + (j / 2)) * 
                          (sino_size / 4)];
          fcopy(&attn[(((i * num_sinos) * _tot_Z) + j) * sino_size], ftmp_ptr, (sino_size / 4));
        }
        /* Check for no smoothing and output data */
        if (_Smooth_Iters < 1) {
          if (_verbose) fprintf(stdout, "Output atten data.\n");
          frmin = LARGEF;                      /* Minimum value in frame */
          frmax = NLARGEF;                     /* Maximum value in frame */
          /* Point to the float atten array */
          attn = phist_data->attn;
          for (j = 0; j < ((_tot_Z + 1) / 2); j++) {
            /* Check for min and max in this plane */
            for (k = 0; k < (sino_size / 4); k++) {
              if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
              if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
            }
            /* Output each "float" atten sinogram */
            ErrStr = Data_Write(pattn_info, (char *) attn, 
                                PROC_FLOAT, (unsigned int) (sino_size / 4));
            if (ErrStr != NULL) {
              return(FAILURE);
            }
            attn += (sino_size / 4);
          }
        }
      } else if ((_nAxes == 1) && (_debug & DEBUG_ATTN_BIG_BLOCK)) {     /* Just output the "regular" one */
        /* Point to the float atten array */
        attn = phist_data->attn;
        /* Essentially NO least significant bit ("half" the number of crystals) */
        /*   The "alternating" is every other bin, every other plane */
        /* Fill the "even" planes up first */
        for (j = 0; j < _tot_Z; j += 2) {
          /* Get pointer to prompts sinogram */
          ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z) + j) * 
                          sino_size];
          for (k = 0; k < nangs; k += 2) {
            /* Get 2 "rows" */
            for (l = 0; l < nprojs; l++) {
              ftmp_ptr[(k * nprojs) + l] += ftmp_ptr[((k + 1) * nprojs) + l];
            }
            /* Interpolate "missing" ones */
            for (l = 1; l < (nprojs - 1); l += 2) {
              ftmp_ptr[(k * nprojs) + l] = (ftmp_ptr[(k * nprojs) + (l - 1)] + ftmp_ptr[(k * nprojs) + (l + 1)]) / 2.0F;
            }
            /*   and the "end" one */
            ftmp_ptr[(k * nprojs) + (nprojs - 1)] = ftmp_ptr[(k * nprojs) + (nprojs - 2)];
          }
          /* Interpolate the "intermediate" rows */
          for (k = 1; k < (nangs - 1); k += 2) {
            for (l = 0; l < nprojs; l++) {
              ftmp_ptr[(k * nprojs) + l] = (ftmp_ptr[((k - 1) * nprojs) + l] + ftmp_ptr[((k + 1) * nprojs) + l]) / 2.0F;
            }
          }
          /*   and the "end" angle */
          k = (nangs - 1);
          for (l = 1; l < nprojs; l++) {
            ftmp_ptr[(k * nprojs) + l] = (ftmp_ptr[((k - 1) * nprojs) + l] + ftmp_ptr[nprojs - l]) / 2.0F;
          }
          /*     and the "first" projection */
          ftmp_ptr[(k * nprojs)] = (ftmp_ptr[((k - 1) * nprojs)] + ftmp_ptr[(k * nprojs) + 1]) / 2.0F;
        }
        /* "Shift" planes to account for "combining" */
        for (j = 0; j < (_tot_Z - 1); j += 2) {
          /* Get pointer to prompts sinogram */
          ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z) + j) * sino_size];
          fcopy(ftmp_ptr, &ftmp_ptr[sino_size], sino_size);
        }
        /* Extrapolate the "first" plane */
        /* Get pointer to prompts sinogram */
        ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z)) * sino_size];
        for (k = 0; k < sino_size; k++) {
          rtmp = (float) ftmp_ptr[k] - (((float) ftmp_ptr[(2 * sino_size) + k] - ftmp_ptr[k]) / 2.0F);
          ftmp_ptr[k] = rtmp;
        }
        /* Extrapolate the "last" plane */
        /* Get pointer to prompts sinogram */
        ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z) + (_tot_Z - 4)) * sino_size];
        for (k = 0; k < sino_size; k++) {
          rtmp = (float) ftmp_ptr[(2 * sino_size) + k] + 
                         (((float) ftmp_ptr[(2 * sino_size) + k] - ftmp_ptr[k]) / 2.0F);
          ftmp_ptr[(3 * sino_size) + k] = rtmp;
        }
        /* Interpolate the remaining "odd" planes */
        for (j = 1; j < (_tot_Z - 2); j += 2) {
          /* Get pointer to prompts sinogram */
          ftmp_ptr = &attn[(((i * num_sinos) * _tot_Z) + j) * sino_size];
          for (k = 0; k < sino_size; k++) {
            ftmp_ptr[sino_size + k] = (ftmp_ptr[k] + ftmp_ptr[(2 * sino_size) + k]) / 2;
          }
        }
        /* Check for no smoothing and output data */
        if (_Smooth_Iters < 1) {
          if (_verbose) fprintf(stdout, "Output atten data.\n");
          frmin = LARGEF;                      /* Minimum value in frame */
          frmax = NLARGEF;                     /* Maximum value in frame */
          /* Point to the float atten array */
          attn = phist_data->attn;
          for (j = 0; j < _tot_Z; j++) {
            /* Check for min and max in this plane */
            for (k = 0; k < sino_size; k++) {
              if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
              if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
            }
            /* Output each "float" atten sinogram */
            ErrStr = Data_Write(pattn_info, (char *) attn, 
                                PROC_FLOAT, (unsigned int) sino_size);
            if (ErrStr != NULL) {
              return(FAILURE);
            }
            attn += sino_size;
          }
        }
      }
      /* Check for smoothing... */
      if (_Smooth_Iters > 0) {
        if (_verbose) fprintf(stdout, "Threshold smoothing atten data.\n");
        Errflg = smooth_attn(phist_data);
        if (Errflg) {
          sprintf(ErrBuf, "Error during threshold smoothing of atten data.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          return(FAILURE);
        }
        if (_verbose) fprintf(stdout, "Output smoothed atten data.\n");
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        /* Point to the float atten array */
        attn = phist_data->attn;
        for (j = 0; j < _tot_Z; j++) {
          /* Check for min and max in this plane */
          for (k = 0; k < sino_size; k++) {
            if (attn[k] < frmin) frmin = attn[k];     /* Minimum? */
            if (attn[k] > frmax) frmax = attn[k];     /* Maximum? */
          }
          /* Output each "float" atten sinogram */
          ErrStr = Data_Write(pattn_info, (char *) attn, 
                              PROC_FLOAT, (unsigned int) sino_size);
          if (ErrStr != NULL) {
            return(FAILURE);
          }
          attn += sino_size;
        }
      }
      psub_hdr->minimum = frmin / _randoms_scale_factor;             /* Minimum value in frame */
      psub_hdr->maximum = frmax / _randoms_scale_factor;             /* Maximum value in frame */
      if (_verbose) fprintf(stdout, "Output frame header.\n");
      /* "frame" done, so update "header" */
      ErrStr = Frame_End(pattn_info, 
                         _input_frame, _input_event, _input_gate, _input_bed);
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        return(FAILURE);
      }
      
      /* Check for output TX scatter correction */
      if (_tx_scatter_file) {
        _pscat_info->sub_hdr.minimum = sc_frmin;             /* Minimum value in frame */
        _pscat_info->sub_hdr.maximum = sc_frmax;             /* Maximum value in frame */
        if (_verbose) fprintf(stdout, "Output frame header.\n");
        /* "frame" done, so update "header" */
        ErrStr = Frame_End(_pscat_info, 
                           _input_frame, _input_event, _input_gate, _input_bed);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          return(FAILURE);
        }
      }
    }

    _frame_count++;                   /* Increment frame count */
    
    /* Get time for writing attenuation correction */
    time(&t1);
    del_t = difftime(t1, t0);
    //fprintf(stdout, " Attenuation correction writing time: %f secs.\n", del_t);
    
    return(SUCCESS);
}


/* output_comp_blank

      This subroutine generates a component-based blank from a rotating 
    source based on parameters setup within the main routine. Both SSRB and 
    full 3D normalizations are supported. 

*/

int output_comp_blank(pHist_Data phist_data, pData_Info pblank_info)
{
    int i, ii, j, k, l, Errflg, itmp, nprojs, nangs, sino_size, out_sino_size;
    int cur_Z, cur_Axis, nSegs, off_Z, nprojs_d2, nprojs_d4, nprojs_d8, nprojs_3_4;
    int cpr_d2, cpr_d4, cpr_d8;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, ax, ay, bx, by, bx_start;
    int tot_crys, study_inter_cnt, itmpA, itmpB, axial_offset;
    int r_theta, calc_proj, calc_theta, calc_ring_diff, calc_axis, calc_plane_offset;
    int cur_view, local_events[2];
    int min_scans, nrm_smooth;
    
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
    
    float rtmp, smin, smax, scnts, scnts_tmp, savg, frmin, frmax, direct_corr;
    float blmin, blmax, frscale, decay_factor, gating_factor, input_trues;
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
    
    char str0[STRLEN], ErrBuf[STRLEN], *ErrStr;
    
    Comp_Norm_Data comp_norm_data;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    
    FILE *fptr;
    

    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    sprintf(ErrBuf, "Computing blank components.");
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    /* Get pointer to output file main and sub headers */
    pmain_hdr = &pblank_info->main_hdr;
    psub_hdr = &pblank_info->sub_hdr;
    
    /* Set minimum number of scans for component generated blank */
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
    nprojs_3_4 = nprojs_d2 + nprojs_d4;     /*    and 3/4 of projections */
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
        }
      }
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
    
    /* Initialize component data structure */
    Errflg = init_comp_norm_data(&comp_norm_data);
    if (Errflg) {
      sprintf(ErrBuf, " Error initializing component data structure.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    
    /* Create component data arrays */
    Errflg = create_comp_norm_data(&comp_norm_data);
    if (Errflg) {
      sprintf(ErrBuf, " Error creating component data structure.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      /* Free any arrays that DID get created */
      free_comp_norm_data(&comp_norm_data);
      return(FAILURE);
    }
    
    /* Setup pointers to each of the component data arrays */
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
    for (i = 0; i < study_inter_cnt; i++) {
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
    
    /* Check for generating blank from debug component blank */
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
        sprintf(ErrBuf, "Error opening crystal crystal efficiency file - %s.", str0);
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
      /* Sinogram data..., but works... */
      /* Check for internal listmode histogramming */
      if (_norm_list_done) {          /* Blank sinogram histogrammed internally */
        /* Set the input scale factor ("1.0") */
        frscale = 1.0F;
        /* Convert "int" sinogram to "float" sinogram */
        for (i = 0; i < _tot_Z; i++) {
          /* Get pointer to current sinograms */
          tmp_ptr = &sino[i * sino_size];
          ftmp_ptr = &fsino[i * sino_size];
          /* It's a "blank", no plane source correction needed */
          for (j = 0; j < nangs; j ++) {
            for (k = 0; k < nprojs; k++) {
                *ftmp_ptr = (float) *tmp_ptr;
                tmp_ptr++;
                ftmp_ptr++;
            }
          }
        }
        /* Set the input scale factor */
        frscale = 1.0F;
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
        }
      }
      /* Get the total "trues" in blank, but ONLY over central 1/2 */
      input_trues = 0.0F;
      for (i = 0; i < _tot_Z; i++) {
        /* Get pointer to current sinogram */
        ftmp_ptr = &fsino[i * sino_size];
        for (j = 0; j < nangs; j++) {
          itmp = j * nprojs;
          for (k = nprojs_d4; k <= nprojs_3_4; k++) {
            /* Add to total */
            input_trues += ftmp_ptr[itmp + k];
          }
        }
      }
      /* Scale it */
      input_trues *= frscale;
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
                /* Check for "valid" LOR in the sinogram */
                if (_block_mask[itmp + ii] == 1.0F) {
                  avg_sino[itmp + ii] += (rtmp * ftmp_ptr[itmp + ii]);
                }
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
                  /* Check for "valid" LOR in the sinogram */
                  if (_block_mask[itmp + ii] == 1.0F) {
                    avg_sino[itmp + ii] += (rtmp * ftmp_ptr[itmp + ii]);
                  }
                }
              }
            }
          }
        }
        /* Average sinogram is now complete - take "average" average across ALL planes */
        savg = (1.0F / (float) _tot_Z);
        /* Clear "average" profile and counts */
        fzero(crys_avg, nprojs);
        izero(cur_sino, nprojs);
        /* "Normalize" average sinogram and get "average" geometric factor */
        for (j = 0; j < nangs; j++) {
          itmp = j * nprojs;
          for (k = 0; k < nprojs; k++) {
            /* Check for "valid" LOR in the sinogram and "normalize" to samples */
            if (_block_mask[itmp + k] == 1.0F) {
              avg_sino[itmp + k] *= savg;
              crys_avg[k] += avg_sino[itmp + k];
              cur_sino[k]++;
            }
          }
        }
        /* Set average profile - "normalize" by mask */
        savg = 1.0F / (float) nangs;
        for (j = 0; j < nprojs; j++) {
          if (cur_sino[j] > 0) rtmp = (crys_avg[j] * savg) / (float) cur_sino[j];
          else rtmp = 0.0F;
          if (rtmp != 0.0F) crys_avg[j] = (1.0F / rtmp);
          else crys_avg[j] = 0.0F;
        }
        /* Clear crystal interference pattern and "counts" */
        fzero(crys_inter, study_inter_cnt);
        izero(cur_sino, study_inter_cnt);
        /* Calculate the crystal interference pattern with the "average" geometric correction */
        for (i = 0; i < nangs; i++) {
          /* Get current "crystal" position in array */
          cur_view = (i % _trans_crys_per_blk) * nprojs;
          itmp = i * nprojs;
          for (j = 0; j < nprojs; j++) {
            /* Check for "valid" LOR in the sinogram and "normalize" to samples */
            if (_block_mask[itmp + j] == 1.0F) {
              crys_inter[cur_view + j] += (avg_sino[itmp + j] * crys_avg[j]);
              cur_sino[cur_view + j]++;
            }
          }
        }
        /* Make it the "average" and "normalize" to samples */
        rtmp = (float) nangs / (float) _trans_crys_per_blk;
        for (i = 0; i < study_inter_cnt; i++) {
          if (cur_sino[i] > 0) crys_inter[i] = ((crys_inter[i] / rtmp) / (float) cur_sino[i]);
          else crys_inter[i] = 0.0F;
        }
        /* Use central portion for "extending" */
        for (i = 0; i < _trans_crys_per_blk; i++) {
          itmp = i * nprojs;
          for (j = 0; j < nprojs_d2; j++) {
            /* Do "end" part */
            if (j != 0) {
              itmpA = nprojs_d2 + j;
              if (cur_sino[itmp + itmpA] <= 0) {
                itmpB = itmpA - (2 * _trans_crys_per_blk);
                crys_inter[itmp + itmpA] = crys_inter[itmp + itmpB];
              }
            }
            /* Do "front" part */
            itmpA = nprojs_d2 - j - 1;
            if (cur_sino[itmp + itmpA] <= 0) {
              itmpB = itmpA + (2 * _trans_crys_per_blk);
              crys_inter[itmp + itmpA] = crys_inter[itmp + itmpB];
            }
          }
        }
      
        /* Get actual transaxial geometric correction */
        sprintf(ErrBuf, " Calculating crystal geometric component.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
      
        /* Clear geometric profile and counts */
        fzero(crys_avg, nprojs);
        izero(cur_sino, nprojs);
        for (i = 0; i < nangs; i++) {
          itmp = i * nprojs;
          /* Get current "crystal" position in array */
          cur_view = (i % _trans_crys_per_blk) * nprojs;
          for (j = 0; j < nprojs; j++) {
            /* Check for "valid" LOR in the sinogram and "normalize" to samples */
            if (_block_mask[itmp + j] == 1.0F) {
              if (crys_inter[cur_view + j] != 0.0F) {
                crys_avg[j] += (avg_sino[itmp + j] / crys_inter[cur_view + j]);
              } else {
                crys_avg[j] += 1.0F;
              }
              cur_sino[j]++;
            }
          }
        }
        /* Use central portion for "extending" */
        for (i = 0; i < nprojs_d2; i++) {
          /* Do "end" part */
          if (i != 0) {
            itmp = nprojs_d2 + i;
            if (cur_sino[itmp] <= 0) {
              crys_avg[itmp] = crys_avg[itmp - 1];
              cur_sino[itmp] = cur_sino[itmp - 1];
            }
          }
          /* Do "front" part */
          itmp = nprojs_d2 - i - 1;
          if (cur_sino[itmp] <= 0) {
            crys_avg[itmp] = crys_avg[itmp + 1];
            cur_sino[itmp] = cur_sino[itmp + 1];
          }
        }
        /* In case of "edges" use a flat one */
        savg = 0.0;
        rtmp = (float) nangs;
        for (i = 0; i < nprojs; i++) {
          crys_avg[i] = ((crys_avg[i] / rtmp) / (float) cur_sino[i]);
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
       //for (by = 0; by < _axial_crys; by++) {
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
          //for (bx = 0; bx < _crys_per_ring; bx++) {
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
      }     /* End of crystal efficiency loop */
     }
    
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
      strcpy(str0, _base_blank_dir);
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
      strcpy(str0, _base_blank_dir);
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
      sprintf(ErrBuf, "Error opening crystal crystal efficiency file - %s.", str0);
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
   
    /* Now calculate the blank for current span/ring difference */
    sprintf(ErrBuf, "Generating blank from components.");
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
              rtmp = faxial_avg[itmp] * crys_avg[l] * crys_inter[cur_view + l] * (*ftmp_ptr);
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
                rtmp = faxial_avg[itmp] * crys_avg[l] * crys_inter[cur_view + l] * (*ftmp_ptr);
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
    
    /* Scale to "mean" of 1.0 */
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
    
    sprintf(ErrBuf, "Writing component generated blank."); 
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);  
    
    /* Output generated norm */
    /* Set subheader to current values */
    /* Data file pointer */
    Update_Data_Pointer(pblank_info);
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
    /* Get the scale factor */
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
    
    // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
    //for (i = 0; i < _gating_bins; i++) {
    for (i = 0; i < 1; i++) {
      /* Get the total "trues" in blank ONLY in the central 1/2 */
      savg = 0.0F;
      for (j = 0; j < num_sinos; j++) {
        for (k = 0; k < _tot_Z; k++) {
          /* Get pointer to current sinogram */
          ftmp_ptr = &fsino[((((i * num_sinos) + j) * _tot_Z) + k) * sino_size];
          for (l = 0; l < nangs; l++) {
            itmp = l * nprojs;
            for (ii = nprojs_d4; ii <= nprojs_3_4; ii++) {
              /* Add to total */
              savg += ftmp_ptr[itmp + ii];
            }
          }
        }
      }
      /* Scale current blank to match input blank counts */
      rtmp = psub_hdr->scale_factor * savg;
      if (_debug & DEBUG_INPUT_COMP_NORM) input_trues = rtmp;
      if (rtmp > 0.0F) {
        rtmp = (input_trues / rtmp);
        for (j = 0; j < num_sinos; j++) {
          for (k = 0; k < _tot_Z; k++) {
            /* Get pointer to current sinogram */
            ftmp_ptr = &fsino[((((i * num_sinos) + j) * _tot_Z) + k) * sino_size];
            for (l = 0; l < sino_size; l++) {
              ftmp_ptr[l] *= rtmp;
            }
          }
        }
      }
      
      /* Now output blank */
      for (j = 0; j < num_sinos; j++) {
        lmin = MAX_POS_INT32;                /* Minimum value in blank frame */
        lmax = MAX_NEG_INT32;                /* Maximum value in blank frame */
        blmin = LARGEF;                      /* Minimum value in blank frame */
        blmax = NLARGEF;                     /* Maximum value in blank frame */
        frmin = LARGEF;                      /* Minimum value in frame */
        frmax = NLARGEF;                     /* Maximum value in frame */
        for (k = 0; k < _tot_Z; k++) {
          /* Get pointer to current sinogram */
          ftmp_ptr = &fsino[((((i * num_sinos) + j) * _tot_Z) + k) * sino_size];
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
          ErrStr = Data_Write(pblank_info, (char *) ftmp_ptr, 
                              PROC_FLOAT, (unsigned int) out_sino_size);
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
          ErrStr = Frame_End(pblank_info, 
                             _input_frame, _input_event, _input_gate, _input_bed);
        } else {
          // DFN 04/23/03 Changed to do a SINGLE gate for each process cycle
          /* "frame" done, so update "header" */
          ErrStr = Frame_End(pblank_info, 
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

    
    /* Get time for writing component generated blank */
    time(&t2);
    del_t = difftime(t2, t1);
    sprintf(ErrBuf, " Component generated blank writing time: %f secs.", del_t);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    /* Free any arrays that have been created */
    free_comp_norm_data(&comp_norm_data);

    _frame_count++;                   /* Increment frame count */
    
    /* Get time for full component generated blank processing */
    del_t = difftime(t2, t0);
    sprintf(ErrBuf, " Component generated blank processing time: %f secs.", del_t);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    return(SUCCESS);
}

