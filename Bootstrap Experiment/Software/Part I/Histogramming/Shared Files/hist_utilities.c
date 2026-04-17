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
**   $Archive:   //CMSServer/PVCS/CCM/archives/Projects/Common/hist/hist_utilities.c-arc  $
**  $Workfile:   hist_utilities.c  $
**    $Author:   newport  $
**  $Revision:   1.1  $
**      $Date:   Apr 05 2005 14:25:54  $
**   $Modtime:   Apr 05 2005 10:58:58  $
**
*******************************************************************************/


/*

   hist_utilities.c
   
    This file contains subroutines that are used by various other histogramming 
   subroutines.
   
   NOTE: microPET is a registered trademark of Concorde Microsystems, Inc.
   
    The routines contained within this file are:

            main


*/

#define HIST_UTILITIES_ROUTINES

/*   Include header for "support". Note that ALL globals and 
    structures are defined in this header file. */
#include "hist.h"
//#include "float.h"


/* clear_TX

     Subroutine that "clears" all of the TX source variables/parameters prior 
    to beginning histogramming. This permits multiple passes through the listmode data.

*/
void clear_TX()
{
    

    /* Variables used for TX source positions */
    _tx_head = 0;                       /* Head at point source position */
    _tx_ax = 0;                         /* Transaxial crystal */
    _tx_ay = 0;                         /* Axial crystal */
    _tx_ay_f = 0.0F;                    /* Axial crystal, as a float */
    _prev_tx_ax = -1;                   /* Previous transaxial crystal */
    _prev_tx_ay = -1;                   /* Previous axial crystal */
    _cur_dwell_time = 0;                /* Dwell time for current "crystal" position */
    _dwell = 1;                         /* Dwell value for histogramming */
    _tx_offset = 0.0F;                  /* Amount of "offset" in position */
    _tx_rot = 0.0F;                     /* "Current" pt source rotation */
    _tx_axial = 0;                      /* "Current" pt source axial value */
    _tx0_axial = 0;                     /* Previous optical switch revs */
    _tc0_tx_time = 0;                   /* Previous TX time for rate calc t(0) */
    _tm0_tx_rot = 0;                    /* Last pt source rotation t(0) */
    _tm0_tx_axial = 0;                  /* Last pt source axial value t(0) */
    _tm0_tx_time = 0;                   /* Previous TX time for rate calc t(0) */
    _del_tx_0 = 0.0F;                   /* Rate of pt src pos */
    _tm1_tx_rot = 0;                    /* t(-1) pt source rotation */
    _tm1_tx_axial = 0;                  /* t(-1) pt source axial value */
    _tm1_tx_time = 0;                   /* t(-1) TX time for rate calc */
    _del_tx_m1 = 0.0F;                  /* Rate at t(-1) of pt src pos */
    _tm2_tx_rot = 0;                    /* t(-2) pt source rotation */
    _tm2_tx_axial = 0;                  /* t(-2) pt source axial value */
    _tm2_tx_time = 0;                   /* t(-2) TX time for rate calc */
    _tx_accel = 0.0F;                   /* Current acceleration of pt src */
    _tx_delay = 0.0F;                   /* Delay in reading pt src encoder */
    _tx_delay_sq = 0.0F;                /*   and its square */
    _tx_velocity = 0.0F;                /* Average velocity */
    _tc_velocity = 0.0F;                /* Returned velocity (float) */
    _tc_accel = 0.0F;                   /* Returned acceleration (float) */
    _l_tx_velocity = 0L;                /* Returned velocity */
    _first_tx_pos = FALSE;              /* No point source info yet */
    _second_tx_pos = FALSE;             /*   not quite yet */
    _revs_per_scan = 0;                 /* Number of revolutions per scan */
    _total_scans = 0;                   /* Total number of scans */
    _rev_end = 0;                       /* Revolution to decelerate at (in) */
    _rot_end = 0;                       /* Rotation position to decelerate at */
    _rev_stop = 0;                      /* Revolution to decelerate at (out) */
    _rot_stop = 0;                      /* Rotation position to decelerate at */
    _cur_pass = 0;                      /* Current passes count */
    _next_sw = 0;                       /* Next axial position at optical sw */
    _optical_time = 0;                  /*   and previous time */
    _optical_cnt = 0;                   /*   and optical switch count */
    _extra_optical = 0;                 /*   and extra ones */
    _reset_optical = FALSE;             /*   and reset of optical switch sensing */
    _got_optical = FALSE;               /*   and just an optical indicator */
    _enc_counter = 0;                   /* Encoder counter value */
    _hist_enc_counter = 0;              /* Encoder counter ONLY during histogramming */
    _axial_errcnt = 0;                  /* Axial error count */
    
    _line_src_begin_rev = 0;            /* Beginning rev # */
    _line_src_end_rev = 0;              /* Ending rev # at motion reversal */
    
    _encoder_velocity = 0;              /* Velocity in steps per sec */
    _scan_velocity = 0.0;               /* Velocity of source (steps/"tick") */
    _encoder_time = 0;                  /* Time of current encoder reading */
    _prev_encoder_time = 0;             /* Time of previous encoder reading */
    _prev_encoder_velocity = 0;         /* Previous velocity in steps per sec */
    _prev_scan_velocity = 0.0;          /* Previous velocity of source (steps/"tick") */
    _src_encoder = -1;                  /* Source encoder via counter */
    _prev_src_encoder = -1;             /* Previous source encoder via counter */
    _encoder_position = -1L;            /* Total encoder position */
    _prev_encoder_position = -1L;       /* Previous total encoder position */
    _cur_time_encoder_position = -1L;   /* Current time mark total encoder position */
    _encoder_rotation = -1;             /* Src rotation position based on encoder */
    _encoder_axial = -1;                /* Src axial position based on encoder */
    _encoder_reset = TRUE;              /* Flag indicating that encoder has been reset */
    _direction_reversal = FALSE;        /* Flag indicating a direction reversal */
    _encoder_at_optical = -1;           /* Encoder counter at last optical switch */
    _axial_at_reset = -1;               /* Axial position at encoder reset */

    /* pt src calibration */
    _cal_tx_ax = 0;                     /* Calibration point - transaxial crystal */
    _cal_tx_ay = 0;                     /*                   - axial crystal */
    _cal_transaxial = 0.0F;             /* Transaxial calibration correction - fraction */
    _cal_axial = 0.0F;                  /* Axial calibration correction - revolution */

    _tx_time = 0;                       /* "Past" time for TX source */
    _left_time = 0;                     /* Time spent on "left" side of ring */
    _right_time = 0;                    /*   and on "right" side of ring */
    _max_rot = -1;                      /* Maximum rotation value */
    
    _min_enc_diff = MAX_POS_INT32;      /* Min diff between calc and encoder */
    _max_enc_diff = MAX_NEG_INT32;      /* Max diff between calc and encoder */
    _tot_enc_diff = 0L;                 /* Total diff between calc and encoder - for average */
    _sq_enc_diff = 0L;                  /* Square of diff between calc and encoder - for standard deviation */
    _min_enc_diff_time = -1;            /*   Time that min occurred */
    _max_enc_diff_time = -1;            /*   Time that min occurred */
    
}

/* clear_horizontal_bed

     Subroutine that "clears" all of the horizontal bed variables/parameters prior 
    to beginning histogramming. This permits multiple passes through the listmode data.

*/
void clear_horizontal_bed()
{
    
    /* Variables used for bed position */
    _horiz_bed_pos = -1.0F;                 /* Horizontal bed position not known... */
    _prev_horiz_bed_pos = -1.0F;            /*   as well as the previous position */
    _prev_horiz_bed_enc = -1;               /*   and the previous encoder pos */
    _horiz_bed_cnt = 0;                     /*   count of horizontal bed positions */
    // DFN 09/11/03 Variables for continuous bed motion
    _horiz_cbm_frame_time = -1L;            /* Cont. bed motion "frame" starting time */
    _horiz_bed_start = -1.0F;               /* Starting horizontal bed position */
    _horiz_bed_end = -1.0F;                 /*   ending horizontal bed position */
    _horiz_bed_passes = 0;                  /*   total number of passes */
    _cur_horiz_bed_pass = 0;                /*   current number of passes */
    _horiz_cbm_plane_steps = 0;             /*   number of horizontal CBM plane steps */
    _cur_horiz_cbm_step = -1.0F;            /*   horizontal bed position for current CBM plane step */
    _next_horiz_cbm_step = -1.0F;           /*   horizontal bed position for next CBM plane step */
    _horiz_cbm_start = FALSE;               /*   horizontal bed cont. motion started */
    _new_horiz_cmb_step = FALSE;            /*   horizontal bed step flag */
    _horiz_cbm_direction = NO_HORIZ_CBM;    /*   unknown horizontal direction */
    _horiz_cbm_initial_direction = NO_HORIZ_CBM;  /*   Initial unknown horizontal direction */
    _horiz_cbm_plane = 0;                   /*   current horizontal bed plane position */
    _horiz_bed_reverse = FALSE;             /*   flag indicating a horizontal bed motion reversal */
    _horiz_cbm_passes = 0;                  /*   number of bed passes for current frame */
    _cbm_dyn_passes = 0;                    /*   current cont. bed motion dynamic passes */
}

/* clear_vertical_bed

     Subroutine that "clears" all of the vertical bed variables/parameters prior 
    to beginning histogramming. This permits multiple passes through the listmode data.

*/
void clear_vertical_bed()
{
    
/* Variables used for vertical bed position */

    _vert_bed_pos = -1.0F;          /* Vertical bed position not known... */
    _prev_vert_bed_pos = -1.0F;     /*   as well as the previous position */
    _prev_vert_bed_enc = -1;        /*   and the previous encoder pos */
    _vert_bed_cnt = 0;              /*   count of vertical bed positions */

    _vert_bed_start = -1.0F;        /* Starting vertical bed position */
    _vert_bed_end = -1.0F;          /*   ending vertical bed position */
    _vert_bed_passes = 0;           /*   total number of passes */
    _cur_vert_bed_pass = 0;         /*   current number of passes */
}


/* Get_Data_Directory

     This subroutine returns the "default" microPET data directory. Under 
    Windows, the registry is checked for the "key" containing the currently 
    defined data directory. If the key is not found, or the OS is something 
    other than Windows, the "default" is used. On an error, the return is 
    a string containing an error message. Otherwise the return is NULL.

*/
char *Get_Data_Directory(char* DirectoryStr)
{
    char  ErrBuf[STRLEN];

#if EXE_PROC == WINPC_EXE

    HKEY  hMainKey             = NULL;
    DWORD dwRegValueType       = 0;
    DWORD dwRegValueBufferSize = MAX_PATH;
    char  szRegValueBuffer[MAX_PATH];
#endif

    //fprintf(stdout," Size of directory string: %d.\n", sizeof(DirectoryStr));
    if (sizeof(DirectoryStr) <= 0) {
      sprintf(ErrBuf, "Data directory string length <= 0 (Get_Data_Directory).");
      return(&ErrBuf[0]);
    }

#if EXE_PROC == WINPC_EXE

    if (RegOpenKeyEx(HKEY_CURRENT_USER, "Software\\Concorde Microsystems\\microPET Manager\\UserPreferences", 
                     0, KEY_READ, &hMainKey) == ERROR_SUCCESS) {

      if (RegQueryValueEx(hMainKey, "MicroPetDataFolder", NULL, &dwRegValueType, 
                          (unsigned char*)&szRegValueBuffer, &dwRegValueBufferSize) == ERROR_SUCCESS) {
        RegCloseKey(hMainKey);

        if (strlen(szRegValueBuffer) >= MAX_PATH) {
          sprintf(ErrBuf, "Path too long for data directory string length: %d (Get_Data_Directory).", 
                          strlen(szRegValueBuffer));
          return(&ErrBuf[0]);
        }

        strcpy(DirectoryStr, szRegValueBuffer);
        return(NULL);
      }
    }
#endif
    /* A failure somewhere or get data directory for other OS'es, 
         use "default" data directory from header file */
    if (_local) strcpy(DirectoryStr, _ldrive);
    else strcpy(DirectoryStr, _rdrive);
    strcat(DirectoryStr, _def_data_dir);

    return(NULL);

}

/* get_dynamic_incs

      This subroutine gets the "next" dynamic increment from 
    the "list". The process is simple: 2 consecutive items 
    represent the number of dynamic frames at a given dynamic 
    frame time or counts. The first item is the number of frames 
    at the given dynamic increment. The second item is the dynamic 
    frame increment (either "time" or "counts") for these frames, 
    in seconds. If the list is finished or if there is a problem, 
    the previous dynamic frame increment is used for the 
    remaining histogramming. 

*/

void get_dynamic_incs(pItems_Info pdyn_info)
{
    int prev_cbm;
    int64_t prev_dyn;
    float rtmp;
    
    
    /* Get previous dynamic increment */
    prev_dyn = _dyn_inc;
    
    /* Check for any left... */
    if (pdyn_info->current < pdyn_info->total) {
      /* Check for "new" dynamic time */
      if (_dyncnt <= 0) {
        /* Get number of frames to do */
        _dyncnt = pdyn_info->member[pdyn_info->current];
        pdyn_info->current++;             /* Increment current item */
        /* Check for the "end" */
        if (pdyn_info->current < pdyn_info->total) {
          /* Check for "type" of dynamic increment */
          if (_dynflg == DYNAMIC_COUNTS) {
            /* Get the dynamic counts as a float and convert to 64-bit integer */
            rtmp = pdyn_info->f_member[pdyn_info->current];
            _dyn_inc = (int64_t) rtmp;
          } else {
            /* Get the dynamic time, in millisecs, as a float */
            rtmp = (pdyn_info->f_member[pdyn_info->current]) * _time_ticks;
            /*   now use it as an integer... */
            _dyn_inc = (int64_t) rtmp;
          }
          /* Check for any wierd values - use last one if it is */
          if (_dyn_inc <= 0) _dyn_inc = prev_dyn;
          /* Handle dynamic cont. bed motion, just in case */
          prev_cbm = _cbm_dyn_inc;
          _cbm_dyn_inc = (int) pdyn_info->f_member[pdyn_info->current];
          if (_cbm_dyn_inc <= 0) _cbm_dyn_inc = prev_cbm;
          pdyn_info->current++;             /* Increment current item */
        } /* If it is the "end", use last one... */
      }
      /* Just decrement dynamic frame count, no matter what */
      _dyncnt--;
    }
    /* Otherwise, just use what the "old" one was */
    //fprintf(stdout, "\nDynamic mode: %d   value: %I64d.\n", _dynflg, _dyn_inc);
    
    return;
}

/* get_gating_bins

      This subroutine gets the "next" gating parameters from 
    the "list". The process is simple: 2 consecutive items 
    represent the gate input and its corresponding number of 
    gating bins required by the user. The first item is the 
    gate input. The second item is the number of gating bins. 
    If the list is finished or if there is a problem, the previous 
    dynamic frame increment is used for the remaining histogramming. 

*/

int get_gating_bins(pItems_Info pbin_info)
{
    int i, Errflg, itmp, gate_value, bins;
    
    
    Errflg = SUCCESS;                       /* Clear error flag */
    /* Clear gating info */
    _all_gates_found = FALSE;                /* Is there a gate present? */
    _gating_bins = 1;               /* Number of "total" gating bins - "static" is 1 */
    for (i = 0; i < _available_gates; i++) {
      _gate_used[i] = FALSE;        /* Gate being used in study - by "gate" */
      _gate_bins[i] = 0;            /* Number of gate bins for each gate */
      _gate_found[i] = FALSE;       /* Gate found indicator */
      _cur_gate_bin[i] = 0;         /* Current gate bin */
      _gate_cycle_time[i] = 0;      /* Gate cycle time */
      _next_gate_bin_time[i] = 0;   /* Next gate bin time */
      _gate_bin_time[i] = 0.0;      /* Gate bin time */
      _gate_start_time[i] = 0;      /* Last gate bin time (float) */
    }
    /* Check for any left... */
    if (pbin_info->current < pbin_info->total) {
      /* Get gate input value */
      gate_value = pbin_info->member[pbin_info->current];
      pbin_info->current++;             /* Increment current item */
      /* Check for "valid" gate */
      if (gate_value < _available_gates) {
        /* Clear gate used */
        _gate_used[gate_value] = FALSE;
        /* Check for the "end" of the list */
        if (pbin_info->current < pbin_info->total) {
          /* Get the number of bins */
          bins = pbin_info->member[pbin_info->current];
          /* Check for any wierd values - use last one if it is */
          if (bins <= 0)  {
            /* Store number of gate bins */
            _gate_bins[gate_value] = bins;
          } else Errflg = FAILURE;
          pbin_info->current++;             /* Increment current item */
        } else Errflg = FAILURE;
        /* Check for valid gating info */
        if (!Errflg) {
          /* Check for "prior" use */
          if (!_gate_used[gate_value]) {
            _gates++;                 /* Increment number of gates */
          }
          /* Set indicator for gate being used, no matter what */
          _gate_used[gate_value] = TRUE;
        }
      } else Errflg = FAILURE;
    } else Errflg = FAILURE;
    
    /* With list "full", check for valid gating and set total gating bins */
    if (!Errflg) {
      /* Clear initial gate bin value */
      itmp = 1;
      /* Find current gating bin */
      for (i = 0; i < _available_gates; i++) {
        if (_gate_used[i])  {
          itmp *= _gate_bins[i];        /* Get bin multiplier */
        }
      }
      /* Store total gating bins */
      _gating_bins = itmp;
    }
    
    return(Errflg);
}


/* get_min_max_horiz_pos

     This subroutine runs through a listmode data set and returns the 
    minimum and maximum horizontal bed position. This is VERY useful 
    for prematurely terminated continuous bed motion studies.

*/
int get_min_max_horiz_pos(pData_Info plist_info, float *min_bed_pos, float *max_bed_pos)
{
    int current_event, start_test;
    float bed_pos, min_horiz_bed_pos, max_horiz_bed_pos;
    
    char ErrBuf[STRLEN], *ErrStr;
    
    pList_Mode plist_mode = NULL;


    /* Check for valid listmode pointer */
    if (plist_info == NULL) {
      sprintf(ErrBuf, "Error with listmode data file structure pointer.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);
    }
    /* Set listmode structure pointer for file */
    plist_mode = plist_info->plist_mode;
    /* Clear flags and values */
    start_test = FALSE;
    min_horiz_bed_pos = LARGEF;  
    max_horiz_bed_pos = NLARGEF;
    *min_bed_pos = 0.0F;
    *max_bed_pos = 0.0F;
    for (;;) {                        /* Just keeping going until "done" */
      /* Namely, you keep reading the file until a "return" is encountered */
      ErrStr = Get_List_Mode_Event(plist_info);

      /* N'Sync and ready to go, so check for tags and coincidences */
      if (ErrStr == NULL) {         /* Check for errors or EOF */
        /* Process the appropriate event - we're looking ONLY for horizontal bed positions */
        current_event = plist_mode->current_event;
        switch (current_event) {
          /* Are we "done"? */
          case List_EOF_Event:
            /* Return the min and max */
            *min_bed_pos = min_horiz_bed_pos;
            *max_bed_pos = max_horiz_bed_pos;
            /* Check for at least "1" pass */
            if (start_test) {
              if (_remaining_cbm_passes <= 0) _remaining_cbm_passes = 1;
              if (_verbose) {
                fprintf(stderr, "\n  Bed start found with %d passes.\n", _remaining_cbm_passes);
              }
            }
            return(SUCCESS);                    /* Just return */
            break;
          case Horizontal_Bed_Event:            /* Horizontal bed position (cm) */
            /* Check for start of movement */
            if (start_test) {
              bed_pos = plist_mode->horiz_bed_pos;
              /* Check for minimum and maximum bed positions */
              if (bed_pos < min_horiz_bed_pos) min_horiz_bed_pos = bed_pos;
              if (bed_pos > max_horiz_bed_pos) max_horiz_bed_pos = bed_pos;
            }
            break;
          case Horizontal_Bed_Move_Event:       /* Horizontal bed movement information */
            start_test = TRUE;
            break;
          case Horizontal_Bed_Reverse_Event:    /* Horizontal bed direction reversal */
            _remaining_cbm_passes++;
            break;
        }
      } else {
        return(FAILURE);
      }
    }
            
    return(FAILURE);
}


/* get_src_scan_count

     This subroutine runs through a listmode data set and returns the 
    scan count information for a blank/transmission study. This is VERY useful 
    for prematurely terminated blank/transmission studies.

*/
int get_src_scan_count(pData_Info plist_info, int *expected_scan_count, int *actual_scan_count)
{
    int current_event, cur_pass;
    float rtmp;
    
    char ErrBuf[STRLEN], *ErrStr;
    
    double del_t;
    time_t t0, t1;
    
    int64_t tot_events, next_events;
    
    pList_Mode plist_mode = NULL;


    /* Check for valid listmode pointer */
    if (plist_info == NULL) {
      sprintf(ErrBuf, "Error with listmode data file structure pointer.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);
    }
    /* Get initial time for searching */
    time(&t0);
    /* Set listmode structure pointer for file */
    plist_mode = plist_info->plist_mode;
    /* Clear flags and values */
    cur_pass = 0;
    *expected_scan_count = 0;
    *actual_scan_count = 0;
    tot_events = 0L;
    next_events = 1000000L;
    for (;;) {                        /* Just keeping going until "done" */
      /* Namely, you keep reading the file until a "return" is encountered */
      ErrStr = Get_List_Mode_Event(plist_info);

      /* N'Sync and ready to go, so check for tags and coincidences */
      if (ErrStr == NULL) {         /* Check for errors or EOF */
        /* Process the appropriate event - we're looking ONLY for horizontal bed positions */
        current_event = plist_mode->current_event;
        switch (current_event) {
          /* Are we "done"? */
          case List_EOF_Event:
            /* Return the "actual" number of scans */
            if (cur_pass < 1) cur_pass = 1;
            *actual_scan_count = (cur_pass - 1) / 2;
            return(SUCCESS);                    /* Just return */
            break;
          case Source_Scan_Event:               /* Source scan information */
            /* Get the "expected" number of scans */
            *expected_scan_count = plist_mode->total_scans;
            /* Check for debug mode and return if "set" */
            if (_debug & DEBUG_COMP_NORM) {
              *actual_scan_count = plist_mode->total_scans;
              return(SUCCESS);
            }
            break;
          case Source_Velocity_Event:           /* Source velocity */
            /* Each velocity event indicates a "pass"; 2 passes are a "scan" */
            cur_pass++;
            break;
        }
        /* Get total events... */
        tot_events++;
        if (next_events <= tot_events) {
          /* Get time for searching */
          time(&t1);
          del_t = difftime(t1, t0);
          rtmp = (float) tot_events / (float) del_t;
          fprintf(stdout, "Total events: %10I64d  at time %8.1f secs (processing %7d/sec).\r", 
                           tot_events, 
                           ((float) plist_mode->time_counter / _time_ticks), (int) rtmp);
          next_events += 1000000L;
        }
      } else {
        return(FAILURE);
      }
    }
            
    return(FAILURE);
}

#define SINGLES_OUT     5
int _singles_out_counter = 0;
/* get_event

      This subroutine gets the next "event" from the listmode 
    data stream. The data stream is checked for either 64-bit TFA/SYSTRAN 
    or T1394A data format. A packet is processed and reformed into a 
    32-bit packet and certain tag events are also handled by this routine.

*/

int get_event(pData_Info plist_info, pHist_Data phist_data)
{
    static int nbytes; 
    int i;
    int time_val, del_time;
    int cur_axial, cur_rot, bed_pos_val, gate_value;
    int block, block_singles, itmp, cpr_d2, tmp_head;
    int detector_mask, current_seg, last_seg;
    
    int current_event, search_event, search_flg, gate_time;
    int *dwell_time = NULL;
    
    int64_t itmp64;
    
    float rtmp, avg_singles, avg_raw_singles, current_prompts_avg, current_delays_avg;
    
    char ErrBuf[STRLEN], *ErrStr;
    
    static char            junk8, *ew_8;
    static pEvent_Word16   ew_16;
    static pEvent_Word32   ew_32;
    static Event_Word32    junk;
    static pEvent_Word48   ew_48;
    static pEvent_Word64   ew_64;
    static Event_Word64    tmp_ew_64;
    
    pList_Mode plist_mode = NULL, pgate_list = NULL;
    
    
    /* Check for valid listmode pointer */
    if (plist_info == NULL) {
      sprintf(ErrBuf, "Error with listmode data file structure pointer.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);
    }
    /* Set listmode structure pointer for file */
    plist_mode = plist_info->plist_mode;
    /* Check for valid listmode pointer */
    if (plist_mode == NULL) {
      sprintf(ErrBuf, "Error with listmode structure pointer.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);
    }
    
    /* Get pointer to dwell time histogram */
    dwell_time = phist_data->dwell_time;
    
    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    
    // DFN 04/23/03 Added support for multiple calls (i.e. gating)

    for (;;) {                        /* Just keeping going until "done" */
      /* Namely, you keep reading the file until a "return" is encountered */
      ErrStr = Get_List_Mode_Event(plist_info);

      /* N'Sync and ready to go, so check for tags and coincidences */
      if (ErrStr == NULL) {         /* Check for errors or EOF */
        /* Get sync error count, bytes lost, and bytes read */
        _sync_error_counter = plist_mode->sync_error_counter;
        _sync_bytes_lost = plist_mode->sync_bytes_lost;
        _tbyte_counter = plist_mode->byte_counter;
        /* Set pointer to current "packet" */
        ew_64 = &plist_mode->PRF_event_word;
        /* Process the appropriate event */
        current_event = plist_mode->current_event;
        switch (current_event) {
          /* Are we "done"? */
          case List_EOF_Event:
            return(FAILURE);            /* Just return with failure */
            break;
          /* Point source singles data */
          case Single_Event:            /* Single event, if pt src */
            /* Store current event type - always a prompt */
            _current_event = 1;
            if (_acq_mode == ACQ_SINGLES) {
              _singles_counter++;
              _ptsrc_singles_counter++;    /* Increment "ptsrc" singles acquired */
            
              /*
              if (_hist_on && (_singles_out_counter < SINGLES_OUT)) {
                fprintf(stderr, "\nSingle: (first packet): %x %x %x %x \n", 
                                (int) ew_64->msb0, (int) ew_64->byte0_2, 
                                (int) ew_64->byte0_1, (int) ew_64->byte0_0);
                fprintf(stderr, "   Single: (second packet): %x %x %x %x \n", 
                              (int) ew_64->msb1, (int) ew_64->byte1_2, 
                              (int) ew_64->byte1_1, (int) ew_64->byte1_0);
              }
              */
            
              /* Put single into A detector */
              /* Get transxial location of A detector */
              _ax_crys = plist_mode->ax_crys;
              /* Get axial location of A detector */
              _ay_crys = plist_mode->ay_crys;
              /* Get head for A detector */
              _ax_head = plist_mode->a_head;
              
              /* Check for hyper-resolution singles */
              if (_hyper_res) {
                rtmp = (float) _ax_crys * _crys_tx_adj;
                _ax_crys = (int) rtmp;
                rtmp = (float) _ay_crys * _crys_ty_adj;
                _ay_crys = (int) rtmp;
              }
            
              /* Check for out of range crystal values */
              if ((_ax_crys < 0) || (_ax_crys >= _crys_per_ring) || 
                  (_ay_crys < 0) || (_ay_crys >= _axial_crys)) {
                if (_verbose) {
                  fprintf(stderr, "\nInvalid crystal value: \n");
                  fprintf(stderr, "   A crystal: Head: %d   X: %d  Y: %d.\n",
                              _ax_head, _ax_crys, _ay_crys);
                  fprintf(stderr, "At byte %I64d in listmode file.\n", _tbyte_counter);        
                  /* Check which packet we're working with */
                  if (_packet_type == PACKET_64) {
                    fprintf(stderr, "     Current packet: (lsb packet): %x %x %x %x \n", 
                                    (int) ew_64->msb0, (int) ew_64->byte0_2, 
                                    (int) ew_64->byte0_1, (int) ew_64->byte0_0);
                    fprintf(stderr, "                     (msb packet): %x %x %x %x \n", 
                                  (int) ew_64->msb1, (int) ew_64->byte1_2, 
                                  (int) ew_64->byte1_1, (int) ew_64->byte1_0);
                  } else {
                    fprintf(stderr, "     Current packet: %x %x %x %x %x %x \n",
                                    (int) ew_48->msb, (int) ew_48->byte_4, 
                                    (int) ew_48->byte_3, (int) ew_48->byte_2, 
                                    (int) ew_48->byte_1, (int) ew_48->byte_0);
                    fprintf(stderr, "     Created 64-bit packet: (lsb packet): %x %x %x %x \n", 
                                    (int) ew_64->msb0, (int) ew_64->byte0_2, 
                                    (int) ew_64->byte0_1, (int) ew_64->byte0_0);
                    fprintf(stderr, "                     (msb packet): %x %x %x %x \n", 
                                  (int) ew_64->msb1, (int) ew_64->byte1_2, 
                                  (int) ew_64->byte1_1, (int) ew_64->byte1_0);
                  }
                }
              }
              /*
              if (_hist_on && (_singles_out_counter < SINGLES_OUT)) {
                fprintf(stderr, "   Crystal X: %d %x  Y: %d %x.\n", 
                                _ax_crys, _ax_crys, _ay_crys, _ay_crys);
              }
              */
            
              _event_counter++;           /* Increment event counter */
              _rcved_prompts++;
              /* Change pointers, etc. */
              _tevent_counter++;
          
              return(SUCCESS);
            }
            break;
          case Prompt_Count_Event:                    /* It's a prompt count */
            /* Get count (24-bits) */
            itmp = plist_mode->rcved_count;
            /* "Count" is per 1/5 sec - make it per sec */
            //itmp *= 5;
            /* Get counter channel */
            _counter_channel = plist_mode->counter_channel;
            /*   and "received" count */
            _rcved_count = itmp;
            /* Store values for deadtime use */
            _current_prompts += (int64_t) itmp;
            _prompts_rate_samples++;
            /* Calculate current deadtime multiplier, if everything is "present" */
            if ((_prompts_rate_samples >= NUM_RATE_COUNTERS) && 
                (_delays_rate_samples >= NUM_RATE_COUNTERS) && 
                (_all_singles_present) && 
                (_all_raw_singles_present)) {
              /* Get average singles/CFDs rates */
              avg_singles = 0.0F;
              avg_raw_singles = 0.0F;
              for (i = 0; i < _tot_blks; i++) {
                avg_singles += phist_data->current_singles[i];
                avg_raw_singles += phist_data->current_raw_singles[i];
              }
              avg_singles = (avg_singles / (float) _tot_blks);
              avg_raw_singles = (avg_raw_singles / (float) _tot_blks);
              /* Get average prompts/delays rates */
              current_prompts_avg = ((float) _current_prompts / (float) _prompts_rate_samples);
              current_delays_avg = ((float) _current_delays / (float) _delays_rate_samples);
              /* Get "average" trues rate */
              rtmp = current_prompts_avg - current_delays_avg;
              /* Get current deadtime */
              phist_data->current_deadtime = 
                    Calc_Instant_Global_Deadtime_Factor(rtmp, current_delays_avg, 
                                          avg_singles, avg_raw_singles, _system_deadtime);
              /* Check for histogramming being "on" */
              if (_hist_on) {
                /* Add current deadtime to total and increment samples */
                phist_data->deadtime += phist_data->current_deadtime;
                phist_data->deadtime_samples++;
              }
              /* "Reset" prompts/delays rates and number of samples */
              _current_prompts = 0L;
              _prompts_rate_samples = 0;
              _current_delays = 0L;
              _delays_rate_samples = 0;
            }
            /* Check for histogramming being "on" */
            if (_hist_on) {
              /* Add count to total for given channel */
              if (_counter_channel < NUM_RATE_COUNTERS) {
                _channel_prompt_counts_total[_counter_channel] += (int64_t) itmp;
              }
              /* Add count to current total - 24-bits */
              _prompt_counts_total += (int64_t) itmp;
              /* Increment count and compute current "average" rate */
              _prompt_rcv_count++;
              /* If time > 1/25 sec, compute current "average" rate */
              if (_hist_time > 40L) {
                itmp64 = (int64_t) _hist_time / (int64_t) 40L;
                itmp64 = _prompt_counts_total / itmp64;
              } else {
                itmp64 = _prompt_counts_total;
              }
              /* "Count" is per 1/25 sec - make it per sec */
              _prompt_rate = (int) itmp64 * 25L;
            }
            break;
          case Delay_Count_Event:                    /* It's a delay count */
            /* Get count (24-bits) */
            itmp = plist_mode->rcved_count;
            /* "Count" is per 1/5 sec - make it per sec */
            //itmp *= 5;
            /* Get counter channel */
            _counter_channel = plist_mode->counter_channel;
            /*   and "received" count */
            _rcved_count = itmp;
            /* Store values for deadtime use */
            _current_delays += (int64_t) itmp;
            _delays_rate_samples++;
            /* Check for histogramming being "on" */
            if (_hist_on) {
              /* It's a delay count */
              /* Add count to total for given channel */
              if (_counter_channel < NUM_RATE_COUNTERS) {
                _channel_delay_counts_total[_counter_channel] += (int64_t) itmp;
              }
              /* Add count to current total - 24-bits */
              _delay_counts_total += (int64_t) itmp;
              /* Increment count and compute current "average" rate */
              _delay_rcv_count++;
              /* If time > 1/25 sec, compute current "average" rate */
              if (_hist_time > 40L) {
                itmp64 = (int64_t) _hist_time / (int64_t) 40L;
                itmp64 = _delay_counts_total / itmp64;
              } else {
                itmp64 = _delay_counts_total;
              }
              /* "Count" is per 1/25 sec - make it per sec */
              _delay_rate = (int) itmp64 * 25L;
            }
            break;
          case Time_Event:                  /* Time mark... */
            /* Get the time value */
            time_val = plist_mode->time_mark;
            _last_time_mark = time_val;         /* Save "last" time mark value */
            _prev_time = _cur_time;
            if (_time_counter == 0) {     /* Check for first one */
              _first_time_mark = time_val;      /* Save first time mark value */
              _start_time = time_val;
              _elapsed_time = 0;          /* Clear elapsed time, */
              _frame_time = 0;            /*   first frame start, */
              _cur_time = 0;              /*   current time in frame, */
              _hist_time = 0;             /*   histogramming time, */
              _gate_hist_time = -1;       /*   gating histogramming time, */
              _prev_start = 0;            /*   previous start time, */
              _prev_duration = 0;         /*   previous duration, */
              _new_frame_time = 0;        /*   "new" frame time, */
              _tm1_tx_time = 0;           /*   and "previous" pt source time. */
              _tm2_tx_time = 0;           /*   and "previous" pt source time. */
              _optical_time = -101;       /*   previous optical switch time. */
            }
            if ((_time_counter != 0) && ((_hist_start >= 0) && 
                ((time_val - _first_time_mark) < _hist_start))) {
              _start_time = time_val;
            } else if ((_time_counter != 0) && ((_hist_stop >= 0) && 
                ((time_val - _first_time_mark) >= _hist_stop))) {
              _hist_on = FALSE;            /* Histogramming "off" */
              if (_verbose) fprintf(stderr, "Histogramming stopped.\n");
              return(FAILURE);
            } else if (_time_counter != 0) {
              /* Get current time offset from start of frame */
              _cur_time = time_val - (_start_time + _frame_time);
              /* Check for "rollover" in time tag */
              if (_cur_time < 0) {
                if (_verbose) {
                  fprintf(stdout, "\nRollover time: %I64d %d %d %d %d %d %d\n", 
                                   _time_counter, time_val, _start_time, 
                                   _elapsed_time, _frame_time, _cur_time, 
                                   _prev_time);
                }
                /* Reset current time values to account for "error" */
                _cur_time = _prev_time + 1;    /* Increment current time */
                _start_time = time_val - (_cur_time + _frame_time);
                _rollcnt++;               /* Increment "rollover" count */
              } 
              /* Assume that only 1ms has passed */
              /* _elapsed_time++; */
              del_time = (_cur_time - _prev_time);
              _elapsed_time += del_time;
              /* DFN 07/19/04  Added "correct" support for gating histogramming time */
              if (_hist_on && _tx_hist_on) {
                _hist_time += del_time;
                /* Check for gating and current gate bin */
                if (_use_gating) {
                  if (_all_gates_found && (_cur_gating_bin == _output_gating_bin)) {
                    _gate_hist_time += del_time;
                  }
                }
              }
              /* Is the pt src actually moving... */
              if (((_encoder_velocity == 0) || !_use_optical) && 
                  (_use_encoder == CC_Encoder_Counter)) {
                /* Save the time as t(0) - assumes motion is "stopped" or "reversing" */
                _tc0_tx_time = _cur_time;
                /* Check to see if it's "reversing" */
                if ((_encoder_velocity != 0) && !_use_optical) {
                  /* Turn histogramming off if it's reversing */
                  _hist_on = FALSE;
                }
              } else {
                /* Check for encoder counts */
                if ((_use_encoder != Src_Measured_Encoder) && 
                    (_use_encoder != No_Other_Encoder_Present) && 
                    (_enc_counter > 2)) {
                  /* Calculate the "delta" pt source position and get crystal... */
                  //_tx_rot = (float) plist_mode->calc_encoder_rotation;
                  //_tx_axial = plist_mode->calc_encoder_axial;
                  _tx_rot = (float) plist_mode->encoder_rotation;
                  _tx_axial = plist_mode->encoder_axial;
                  cur_axial = _tx_axial;
                  cur_rot = (int) _tx_rot;
                  /* Get transaxial crystal value */
                  // DFN 07/14/03 Use "float" position instead of "int"
                  //rtmp = (((float) cur_rot / (float) _steps_per_rev) * 
                  _tx_ax = plist_mode->calc_encoder_x_crys;
                  _tx_offset = plist_mode->calc_src_offset;
                  /* Get axial crystal value */
                  //rtmp = (((float) cur_axial * _mm_per_rev) / _axial_pitch) + DEL_TX;
                  rtmp = (float) plist_mode->calc_encoder_y_crys;
                } else {
                  /* Calculate the "delta" pt source position and get crystal... */
                  _tx_axial = (int) plist_mode->calc_src_axial;
                  _tx_rot = plist_mode->calc_src_rotation;
                  cur_axial = _tx_axial;
                  cur_rot = (int) _tx_rot;
                  /* Get transaxial crystal value */
                  // DFN 07/14/03 Use "float" position instead of "int"
                  //rtmp = (((float) cur_rot / (float) _steps_per_rev) * 
                  _tx_ax = plist_mode->calc_src_x_crys;
                  _tx_offset = plist_mode->calc_src_offset;
                  /* Get axial crystal value */
                  //rtmp = (((float) cur_axial * _mm_per_rev) / _axial_pitch) + DEL_TX;
                  rtmp = (float) plist_mode->calc_src_y_crys;
                }
                _tx_ay_f = rtmp;                  /* Axial crystal, as a float */
                // DFN 12/02/04  Check for "fixed" axial pt src
                if (_fixed_tx_ay >= 0.0F) _tx_ay_f = _fixed_tx_ay;
                _tx_ay = (int) _tx_ay_f;
                // DFN 07/14/03 Added multiplier for encoder positioning
                /* Get the head position */
                //if (cur_rot < (_steps_per_rev / 2)) _tx_head = 0;
                rtmp = _tx_rot * (float) _encoder_mult;
                if ((int) rtmp < (_steps_per_rev_mult / 2)) _tx_head = 0;
                else _tx_head = 1; 
                //rtmp = (float) cur_rot + ((float) _intrinsic_crystal_offset * 
                rtmp = _tx_rot + ((float) _intrinsic_crystal_offset * 
                                          ((float) _steps_per_rev / (float) _crys_per_ring));
                rtmp *= _encoder_mult;
                _ptsrc_ax = (int) rtmp % _steps_per_rev_mult;
                _ptsrc_ax_offset = _ptsrc_ax * _steps_per_rev_mult;
                /* Check for histogramming and rotating src modes */
                if (_hist_on && _tx_hist_on && (_acq_mode != ACQ_COIN)) {
                  /* Check for dwell pass */
                  if (_dwell_pass) {
                    /* Increment dwell time */
                    if (((_prev_tx_ax >= 0) && (_prev_tx_ax < _crys_per_ring)) &&
                        ((_prev_tx_ay >= 0) && (_prev_tx_ay < _axial_crys))) {
                      _cur_dwell_time += del_time;
                    }
                    /* Check for "different" position */
                    if ((_tx_ax != _prev_tx_ax) || (_tx_ay != _prev_tx_ay)) {
                      /* Check for "valid" source position and add to dwell time */
                      if (((_prev_tx_ax >= 0) && (_prev_tx_ax < _crys_per_ring)) &&
                          ((_prev_tx_ay >= 0) && (_prev_tx_ay < _axial_crys))) {
                        dwell_time[(_prev_tx_ay *_crys_per_ring) + _prev_tx_ax] += _cur_dwell_time;
                      }
                      /* Clear current dwell time */
                      _cur_dwell_time = 0;
                    }
                  } else {
                    /* Set current dwell value for histogramming */
                    if (((_tx_ax >= 0) && (_tx_ax < _crys_per_ring)) &&
                        ((_tx_ay >= 0) && (_tx_ay < _axial_crys))) {
                      _dwell = dwell_time[(_tx_ay *_crys_per_ring) + _tx_ax];
                    }
                    /* Check for debug */
                    if (_debug & DEBUG_PTSRC_POS) _dwell = 1;
                  }
                } else {
                  /* Clear current dwell time */
                  _cur_dwell_time = 0;
                }
                /* Set "previous" positions */
                _prev_tx_ax = _tx_ax;
                _prev_tx_ay = _tx_ay;
                /* Check for histogramming and get point source position */
                if (!_use_gating || (_use_gating && _all_gates_found)) {
                  if (_hist_on) {
                    if (cur_rot > _max_rot) _max_rot = cur_rot;
                    //if (_txsrc_ptr) fprintf(_txsrc_ptr, " %d %d %d %d %d %d %f %f\n", 
                    //    _cur_time, cur_axial, cur_rot, _tx_head, _tx_ax, _tx_ay, 
                    //    _tx_velocity, _tx_accel);
                  } //else {
                  //  if (_txsrc_ptr) fprintf(_txsrc_ptr, " -1 %d %d %d %f %f\n", 
                  //      _cur_time, cur_axial, cur_rot, _tx_velocity, _tx_accel); 
                  //}
                  /* if (!_hist_on && (cur_axial == 0) && (cur_rot == 0)) */
                  if (!_hist_on && (_acq_mode != ACQ_COIN) &&  
                      ((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) && 
                      ((cur_axial >= 0) && (cur_axial < MAX_AXIAL_VAL) && 
                       (_tx_ay < _axial_crys) && (_tx_ay >= 0))) {
                    next_rot = (_steps_per_rev / 4);
                    rot_dir = 0;
                    _tx_time = _elapsed_time;   /* Set TX time */
                    /* Check for continuous bed motion and "first" bed position information */
                    if (_horiz_cbm_flg) {
                      if (!_horiz_cbm_start && (plist_mode->horiz_bed_counter != 0)) {
                        /* Get current cont. bed plane start times */
                        for (i = 0; i < _tot_Z; i++) {
                          phist_data->cbm_plane_start[i] = _cur_time;
                        }
                        /* Set initial frame start time */
                        _horiz_cbm_frame_time = _cur_time;
                        _horiz_cbm_start = TRUE;
                        /* Store the "current" deadtime value as a "starter" */
                        if (phist_data->current_deadtime > 0.0F) {
                          phist_data->deadtime += phist_data->current_deadtime;
                          phist_data->deadtime_samples++;
                        }
                        _hist_on = TRUE;            /* Histogramming "on" */
                      } else if (_horiz_cbm_start) {
                        /* Store the "current" deadtime value as a "starter" */
                        if (phist_data->current_deadtime > 0.0F) {
                          phist_data->deadtime += phist_data->current_deadtime;
                          phist_data->deadtime_samples++;
                        }
                        _hist_on = TRUE;            /* Histogramming "on" */
                      }
                    } else {
                      /* Store the "current" deadtime value as a "starter" */
                      if (phist_data->current_deadtime > 0.0F) {
                        phist_data->deadtime += phist_data->current_deadtime;
                        phist_data->deadtime_samples++;
                      }
                      _hist_on = TRUE;            /* Histogramming "on" */
                    }
                    if (_verbose) {
                      fprintf(stdout, "ACQ_TX histogramming started at %I64d msecs into data\n", 
                                      _time_counter);
                      if (_debug & DEBUG_PTSRC_POS) {      
                        fprintf(stdout, "      with current axial position %d (crystal %d).\n", 
                                        cur_axial, _tx_ay);
                      }
                    }
                  } else if (!_hist_on && (_acq_mode != ACQ_COIN) &&  
                             (_src_type == TX_LineSrc) && 
                              (cur_axial >= _line_src_begin_rev) && (cur_axial < _line_src_end_rev)) {
                    // DFN 09/11/03 NOTE that this assumes TX line src is ONLY rotating in one direction.
                    next_rot = (_steps_per_rev / 4);
                    rot_dir = 0;
                    _tx_time = _elapsed_time;   /* Set TX time */
                    /* Check for continuous bed motion and "first" bed position information */
                    if (_horiz_cbm_flg) {
                      if (!_horiz_cbm_start && (plist_mode->horiz_bed_counter != 0)) {
                        /* Get current cont. bed plane start times */
                        for (i = 0; i < _tot_Z; i++) {
                          phist_data->cbm_plane_start[i] = _cur_time;
                        }
                        /* Set initial frame start time */
                        _horiz_cbm_frame_time = _cur_time;
                        _horiz_cbm_start = TRUE;
                        /* Store the "current" deadtime value as a "starter" */
                        if (phist_data->current_deadtime > 0.0F) {
                          phist_data->deadtime += phist_data->current_deadtime;
                          phist_data->deadtime_samples++;
                        }
                        _hist_on = TRUE;            /* Histogramming "on" */
                      } else if (_horiz_cbm_start) {
                        /* Store the "current" deadtime value as a "starter" */
                        if (phist_data->current_deadtime > 0.0F) {
                          phist_data->deadtime += phist_data->current_deadtime;
                          phist_data->deadtime_samples++;
                        }
                        _hist_on = TRUE;            /* Histogramming "on" */
                      }
                    } else {
                      /* Store the "current" deadtime value as a "starter" */
                      if (phist_data->current_deadtime > 0.0F) {
                        phist_data->deadtime += phist_data->current_deadtime;
                        phist_data->deadtime_samples++;
                      }
                      _hist_on = TRUE;            /* Histogramming "on" */
                    }
                    if (_verbose) {
                      fprintf(stdout, "ACQ_TX histogramming started at %I64d msecs into data\n", 
                                      _time_counter);
                      if (_debug & DEBUG_PTSRC_POS) {      
                        fprintf(stdout, "      with current axial position %d (crystal %d).\n", 
                                        cur_axial, _tx_ay);
                      }
                    }
                  } else if (_hist_on && (_acq_mode != ACQ_COIN) &&  
                             ((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) && 
                             ((cur_axial > MAX_AXIAL_VAL) || (cur_axial < 0) || 
                              (_tx_ay >= _axial_crys) || (_tx_ay < 0))) {
                    _hist_on = FALSE;            /* Histogramming "off" */
                    if (_verbose) {
                      fprintf(stdout, "ACQ_TX histogramming stopped at %I64d msecs into data\n", 
                                      _time_counter);
                      if (_debug & DEBUG_PTSRC_POS) {
                        fprintf(stdout, "      with current axial position %d (crystal %d).\n", 
                                        cur_axial, _tx_ay);
                      }
                    } 
                  } else if (_hist_on && (_acq_mode != ACQ_COIN) && 
                             (_src_type == TX_LineSrc) && 
                              ((cur_axial < _line_src_begin_rev) || (cur_axial >= _line_src_end_rev))) {
                    // DFN 09/22/03 NOTE that this assumes TX line src is rotating in BOTH directions.
                    _hist_on = FALSE;            /* Histogramming "off" */
                    if (_verbose) {
                      fprintf(stdout, "ACQ_TX histogramming stopped at %I64d msecs into data\n", 
                                      _time_counter);
                      if (_debug & DEBUG_PTSRC_POS) {
                        fprintf(stdout, "      with current axial position %d (crystal %d).\n", 
                                        cur_axial, _tx_ay);
                      }
                    } 
                  }
                }
              }
              if (!_use_gating || (_use_gating && _all_gates_found)) {
                if (!_hist_on && (_acq_mode == ACQ_COIN) && (_cur_time >= _frame_start)) {
                  _tx_time = _elapsed_time;   /* Set TX time */
                  /* Check for continuous bed motion and "first" bed position information */
                  if (_horiz_cbm_flg) {
                    if (!_horiz_cbm_start && (plist_mode->horiz_bed_counter != 0)) {
                      /* Get current cont. bed plane start times */
                      for (i = 0; i < _tot_Z; i++) {
                        phist_data->cbm_plane_start[i] = _cur_time;
                      }
                      /* Set initial frame start time */
                      _horiz_cbm_frame_time = _cur_time;
                      _horiz_cbm_start = TRUE;
                      /* Store the "current" deadtime value as a "starter" */
                      if (phist_data->current_deadtime > 0.0F) {
                        phist_data->deadtime += phist_data->current_deadtime;
                        phist_data->deadtime_samples++;
                      }
                      _hist_on = TRUE;            /* Histogramming "on" */
                    } else if (_horiz_cbm_start) {
                      /* Store the "current" deadtime value as a "starter" */
                      if (phist_data->current_deadtime > 0.0F) {
                        phist_data->deadtime += phist_data->current_deadtime;
                        phist_data->deadtime_samples++;
                      }
                      _hist_on = TRUE;            /* Histogramming "on" */
                    }
                  } else {
                    /* Store the "current" deadtime value as a "starter" */
                    if (phist_data->current_deadtime > 0.0F) {
                      phist_data->deadtime += phist_data->current_deadtime;
                      phist_data->deadtime_samples++;
                    }
                    _hist_on = TRUE;            /* Histogramming "on" */
                  }
                  if (_verbose && _hist_on) {
                    fprintf(stdout, "ACQ_COIN histogramming started at %I64d msecs into data.\n", 
                                    _time_counter);
                  }
                }
                if ((_dynflg == DYNAMIC_TIME) && (_cur_time >= _dyn_inc)) {
                  /* fprintf(stdout, "  Time_Val@BUMP: %x  %d  %d  cnt: %I64d\n", 
                                  time_val, _cur_time, _prev_time, _time_counter); */
                  /* Setup for output of dynamics */
                  _new_frame_time = time_val - _start_time; /* Get new frame start */
                  _end_of_frame = TRUE;       /* Set "end of frame" flag */ 
                }
                if (_use_gating && _all_gates_found) {
                  /* Check for next bin time */
                  for (i = 0; i < _available_gates; i++) {
                    /* Check for "valid" gate */
                    if (_gate_used[i])  {
                      /* Are we "past" due */
                      if (_cur_time >= _next_gate_bin_time[i]) {
                        _gate_start_time[i] += _gate_bin_time[i];
                        _next_gate_bin_time[i] = (int) _gate_start_time[i];
                        _cur_gate_bin[i]++;                  /* Set current gate value */
                        /* Check for "past due" */
                        if (_cur_gate_bin[i] >= _gate_bins[i]) {
                          /* Ooops, out of range */
                          _cur_gate_bin[i] = _gate_bins[i] - 1;
                          _gate_found[i] = FALSE;
                          _all_gates_found = FALSE;
                        } else {
                          _new_gate = TRUE;           /* Set "new gate" */
                        }
                      }
                    }
                  }
                  /* Check for an invalid bin value */
                  if (!_all_gates_found) {
                    /* Clear "new" gate and stop histogramming */
                    _new_gate = FALSE;
                    _hist_on = FALSE;
                  }
                  /* Was there a "new" gate? */
                  if (_new_gate) {
                    /* Clear gate bin value */
                    _cur_gating_bin = 0;
                    itmp = 1;
                    for (i = 0; i < _available_gates; i++) {
                      if (_gate_used[i])  {
                        /* "Increment" gating bin value */
                        _cur_gating_bin += (_cur_gate_bin[i] * itmp);
                        itmp *= _gate_bins[i];        /* Get bin multiplier */
                      }
                    }
                    /* Turn histogramming on */
                    /* Check for continuous bed motion and "first" bed position information */
                    if (_horiz_cbm_flg) {
                      if (!_horiz_cbm_start && (plist_mode->horiz_bed_counter != 0)) {
                        /* Get current cont. bed plane start times */
                        for (i = 0; i < _tot_Z; i++) {
                          phist_data->cbm_plane_start[i] = _cur_time;
                        }
                        /* Set initial frame start time */
                        _horiz_cbm_frame_time = _cur_time;
                        _horiz_cbm_start = TRUE;
                        /* Store the "current" deadtime value as a "starter" */
                        if (phist_data->current_deadtime > 0.0F) {
                          phist_data->deadtime += phist_data->current_deadtime;
                          phist_data->deadtime_samples++;
                        }
                        _hist_on = TRUE;            /* Histogramming "on" */
                      } else if (_horiz_cbm_start) {
                        /* Store the "current" deadtime value as a "starter" */
                        if (phist_data->current_deadtime > 0.0F) {
                          phist_data->deadtime += phist_data->current_deadtime;
                          phist_data->deadtime_samples++;
                        }
                        _hist_on = TRUE;            /* Histogramming "on" */
                      }
                    } else {
                      /* Store the "current" deadtime value as a "starter" */
                      if (phist_data->current_deadtime > 0.0F) {
                        phist_data->deadtime += phist_data->current_deadtime;
                        phist_data->deadtime_samples++;
                      }
                      _hist_on = TRUE;            /* Histogramming "on" */
                    }
                  }
                }
              }
            }
            /* Check for debug output */
            if (_debug_ptr && (_debug & DEBUG_TIME)) {
              fprintf(_debug_ptr, " %I64d %d %d %d %d %d\n", 
                                   _time_counter, time_val, _start_time, 
                                   _elapsed_time, _frame_time, _cur_time);
            }
            /* if (_time_counter < 20) fprintf(stdout, "Tmark: %x.\n", time_val); */
            if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB) && (plist_mode->time_mark > SINGLES_PROB_TIME)) {
              fprintf(_debug_ptr, " Time mark: %d   hist: %d   tx_ay: %d  tx_ax: %d   Encoder: %d    cur_y: %d  cur_x: %d\n", 
                                  plist_mode->time_mark, _hist_on, 
                                  _tx_ay, _tx_ax, plist_mode->encoder_position,
                                  cur_axial, cur_rot);
            }
            _time_counter++;
            break;
          case Raw_Block_Singles_Event:
            /* DFN 04/30/03 Added "raw" singles - unqualified singles 
                              (CFD triggers) */
            /* It's the "new" style with CFDs as well */
            /* Get the block "head" */
            tmp_head = plist_mode->block_head;
            /* Get the block number - NOW it's the ring */
            block = plist_mode->block;
            /* Get the singles rate (regardless of type) */
            block_singles = plist_mode->raw_block_singles;
            /* It's "raw"  singles */
            /* Check for a "valid" block number */
            if ((block >= 0) && (block < _tot_blks)) {
              phist_data->raw_singles[block] += (float) block_singles;
              phist_data->current_raw_singles[block] = (float) block_singles;
              phist_data->raw_singles_samples[block]++;
              if ((_debug & DEBUG_SINGLES) && (block_singles != 0)) {
                fprintf(stdout, "Block %d  Head: %d  System block: %d  raw singles(CFDs): %d.\n", 
                                block, plist_mode->block_head, plist_mode->raw_block, block_singles);
              }
              /* Check for all CFDs being present */
              if (!_all_raw_singles_present) {
                i = 0;
                while ((i < _tot_blks) && (phist_data->current_raw_singles[i] > 0.0F)) i++;
                if (i >= _tot_blks) _all_raw_singles_present = TRUE;
              }
              /* Check for singles mode and bump singles counters */
              if ((_acq_mode == ACQ_SINGLES) && !_dwell_pass && _hist_on && _tx_hist_on) {
                if (((_tx_ax >= 0) && (_tx_ax < _crys_per_ring)) &&
                    ((_tx_ay >= 0) && (_tx_ay < _axial_crys))) {
                  /* It's all "valid", do it */
                  itmp = (((_tx_ay * _crys_per_ring) + _tx_ax) * _tot_blks) + block;
                  phist_data->tx_singles[itmp] += (float) block_singles;
                  phist_data->tx_singles_samples[itmp]++;
                }
              }
            } else {
              //if ((_model != MICROPET2) && (_model != FOCUS_220)) 
              if (_model != MICROPET2) 
                fprintf(stdout, "\n*** Invalid block raw singles (CFDs)- Block %d  Head: %d  System block: %d  raw singles(CFDs): %d.\n", 
                                block, plist_mode->block_head, plist_mode->raw_block, block_singles);
            }
            _reported_raw_singles_counter++;
            /* At least "1" singles present in data stream */
            _singles_present = TRUE;
            break;
          case Block_Singles_Event:
            /* DFN 04/30/03 Added "raw" singles - unqualified singles 
                              (CFD triggers) */
            /* It's the "new" style with CFDs as well */
            /* Get the block "head" */
            tmp_head = plist_mode->block_head;
            /* Get the block number - NOW it's the ring */
            block = plist_mode->block;
            /* Get the singles rate (regardless of type) */
            block_singles = plist_mode->block_singles;
            /* It's qualified singles */
            /* Check for a "valid" block number */
            if ((block >= 0) && (block < _tot_blks)) {
              phist_data->singles[block] += (float) block_singles;
              phist_data->current_singles[block] = (float) block_singles;
              phist_data->singles_samples[block]++;
              if ((_debug & DEBUG_SINGLES) && (block_singles != 0)) {
                fprintf(stdout, "Block %d  Head: %d  System block: %d  singles: %d.\n", 
                                block, plist_mode->block_head, plist_mode->raw_block, block_singles);
              }
              /* Check for all singles being present */
              if (!_all_singles_present) {
                i = 0;
                while ((i < _tot_blks) && (phist_data->current_singles[i] > 0.0F)) i++;
                if (i >= _tot_blks) _all_singles_present = TRUE;
              }
            } else {
              //if ((_model != MICROPET2) && (_model != FOCUS_220)) 
              if (_model != MICROPET2) 
                fprintf(stdout, "\n*** Invalid block single- Block %d  Head: %d  System block: %d  singles: %d.\n", 
                                block, plist_mode->block_head, plist_mode->raw_block, block_singles);
            }
            _reported_singles_counter++;
            /* At least "1" singles present in data stream */
            _singles_present = TRUE;
            break;
          case Horizontal_Bed_Event:          /* Horizontal bed position (cm) */
            bed_pos_val = plist_mode->horiz_bed_encoder;
            if (bed_pos_val != _prev_horiz_bed_enc) {
              _prev_horiz_bed_enc = bed_pos_val;
              _prev_horiz_bed_pos = _horiz_bed_pos;
              _horiz_bed_pos = plist_mode->horiz_bed_pos;
              if (_horiz_bed_ptr) fprintf(_horiz_bed_ptr, " %d  %f  %d\n", 
                  _cur_time, _horiz_bed_pos, bed_pos_val);
            }
            /* Check for continuous bed motion */
            if (_horiz_cbm_flg && _horiz_cbm_start && (_next_horiz_cbm_step >= 0.0F)) {
              if (_horiz_bed_ptr) fprintf(_horiz_bed_ptr, " %d  Cont. Bed step test: %f  %f\n", 
                  _cur_time, _horiz_bed_pos, _next_horiz_cbm_step);
              /* Check for current direction */
              if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
                /* Have we moved a "step"? */
                if (_horiz_bed_pos < _next_horiz_cbm_step) {
                  /* Got a "step" - flag it */
                  _new_horiz_cmb_step = TRUE;
                }
              } else if (_horiz_cbm_direction == HORIZ_CBM_IN) {
                /* Have we moved a "step"? */
                if (_horiz_bed_pos > _next_horiz_cbm_step) {
                  /* Got a "step" - flag it */
                  _new_horiz_cmb_step = TRUE;
                }
              }
            }
            /* Check for minimum and maximum bed positions */
            if (_horiz_bed_pos < _min_horiz_bed_pos) _min_horiz_bed_pos = _horiz_bed_pos;
            if (_horiz_bed_pos > _max_horiz_bed_pos) _max_horiz_bed_pos = _horiz_bed_pos;
            _horiz_bed_cnt++;
            break;
          case Horizontal_Bed_Move_Event:       /* Horizontal bed movement information */
            /* Save current bed position as starting position (cm) */
            _horiz_bed_start = _horiz_bed_pos;
            /* Get bed ending position (cm) */
            _horiz_bed_end = plist_mode->horiz_bed_move_pos;
            /* Get number of passes for movement */
            _horiz_bed_passes = plist_mode->horiz_bed_passes;
            /* Clear current pass count */
            _cur_horiz_bed_pass = 0;
            /* Check for continuous bed motion */
            /* Get starting bed motion direction and number of cont. bed motion plane steps */
            rtmp = _horiz_bed_end - _horiz_bed_start;
            _horiz_cbm_plane_steps = 0;
            if (rtmp == 0.0F) {
              _horiz_cbm_direction = NO_HORIZ_CBM;
              _horiz_cbm_plane_steps = 0;
              /* Set current cont. bed motion plane */
              _horiz_cbm_plane = 0;
            } else if (rtmp < 0.0F) {
              _horiz_cbm_direction = HORIZ_CBM_OUT;
              /* Check to see if motion was "fully" performed */
              if (_horiz_bed_end < _min_list_horiz_bed_pos) {
                _horiz_bed_end = _min_list_horiz_bed_pos;
                rtmp = _horiz_bed_end - _horiz_bed_start;
              }
              while (rtmp < ((float) (-_horiz_cbm_plane_steps) * _axial_plane_size)) 
                _horiz_cbm_plane_steps++; 
              _horiz_cbm_plane_steps--;
              /* Set current cont. bed motion plane */
              //_horiz_cbm_plane = _max_Z + _horiz_cbm_plane_steps - 1;
              //_horiz_cbm_plane = _horiz_cbm_plane_steps - 1;
              _horiz_cbm_plane = _horiz_cbm_plane_steps;
            } else {
              _horiz_cbm_direction = HORIZ_CBM_IN;
              /* Check to see if motion was "fully" performed */
              if (_horiz_bed_end > _max_list_horiz_bed_pos) {
                _horiz_bed_end = _max_list_horiz_bed_pos;
                rtmp = _horiz_bed_end - _horiz_bed_start;
              }
              while (rtmp > ((float) _horiz_cbm_plane_steps * _axial_plane_size)) 
                _horiz_cbm_plane_steps++;
              _horiz_cbm_plane_steps--;
              /* Set current cont. bed motion plane */
              _horiz_cbm_plane = 0;
            }
            /* Set and save initial direction */
            _horiz_cbm_initial_direction = _horiz_cbm_direction;
            _cur_horiz_cbm_step = _horiz_bed_start;
            _next_horiz_cbm_step = _horiz_bed_start + 
                                   ((float) _horiz_cbm_direction * _axial_plane_size);
            /* Check for "negative" positions */
            if (_next_horiz_cbm_step < 0.0F) _next_horiz_cbm_step = 0.0F;
            if (_horiz_bed_ptr) fprintf(_horiz_bed_ptr, " %d  Bed Move event: %f   %f  %d  %f\n", 
                _cur_time, _horiz_bed_start, _horiz_bed_end, _horiz_bed_passes, _next_horiz_cbm_step);
            /* Setup for minimum and maximum bed positions */
            _min_horiz_bed_pos = _horiz_bed_pos;
            _max_horiz_bed_pos = _horiz_bed_pos;
            break;
          case Horizontal_Bed_Reverse_Event:          /* Horizontal bed direction reversal */
            /* Set bed motion reversal flag */
            _horiz_bed_reverse = TRUE;
            /* Change the direction */
            if (_horiz_cbm_direction == HORIZ_CBM_OUT) {
              _horiz_cbm_direction = HORIZ_CBM_IN;
            } else if (_horiz_cbm_direction == HORIZ_CBM_IN) {
              _horiz_cbm_direction = HORIZ_CBM_OUT;
            }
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
            /* Get "new" cont. bed motion steps */
            _cur_horiz_cbm_step = _horiz_bed_pos;
            /*
            _next_horiz_cbm_step = _horiz_bed_start + ((float) (_horiz_cbm_direction * 
                                    (_horiz_cbm_plane + _horiz_cbm_direction)) * _axial_plane_size);
            */
            //_next_horiz_cbm_step = _horiz_bed_start + 
            //                       ((float) ((_horiz_cbm_plane + _horiz_cbm_direction)) * 
            //                                 _axial_plane_size);
            /* Check for "dynamic" cont. bed motion and decrement remaining passes */
            _cbm_dyn_passes++;
            _remaining_cbm_passes--;
            if (_cbm_dyn_flg && _horiz_cbm_flg) {
              /* Check for "completion" */
              if (_cbm_dyn_passes >= _cbm_dyn_inc) {
                /* Setup for output of dynamics */
                _end_of_frame = TRUE;
              }
            }
            _new_frame_time = time_val - _start_time; /* Get new frame start */
            /* Increment number of passes */
            _cur_horiz_bed_pass++;
            if (_horiz_bed_ptr) fprintf(_horiz_bed_ptr, " %d  Bed Reverse event: %f   %d  %f\n", 
                _cur_time, _horiz_bed_pos, _cur_horiz_bed_pass, _next_horiz_cbm_step);
            break;
          case Vertical_Bed_Event:          /* Vertical bed position */
            bed_pos_val = plist_mode->vert_bed_encoder;
            if (bed_pos_val != _prev_vert_bed_enc) {
              _prev_vert_bed_enc = bed_pos_val;
              _prev_vert_bed_pos = _vert_bed_pos;
              _vert_bed_pos = plist_mode->vert_bed_pos;
              if (_vert_bed_ptr) fprintf(_vert_bed_ptr, " %d  %f  %d\n", 
                  _cur_time, _vert_bed_pos, bed_pos_val);
            }
            _vert_bed_cnt++;
            break;
          // DFN 03/08/05 Added support for rotating encoder from Head 1
          case Rotating_Encoder_Event:      /* Rotating encoder from Head 1 */
            if (_use_encoder != Src_Measured_Encoder) {
              /* Set encoder to "counter" */
              _use_encoder = Rotating_Encoder;
              /* Save "old" encoder value and "position" */
              _prev_src_encoder = plist_mode->prev_src_encoder;
              _prev_encoder_position = plist_mode->prev_encoder_position;
              _prev_encoder_time = plist_mode->prev_encoder_time;
              /* Get encoder counter value */
              _src_encoder = plist_mode->src_encoder;
              /* Get current time mark */
              _encoder_time = _cur_time;
              /* Check for encoder reset */
              _encoder_reset = plist_mode->encoder_reset;
              /* Get current axial position AT "reset" based on "measured" */
              _axial_at_reset = plist_mode->axial_at_reset;
              /* Get current position */
              _encoder_rotation = plist_mode->encoder_rotation;
              _encoder_axial = plist_mode->encoder_axial;
              _encoder_position = plist_mode->encoder_position;
              /* Get current "scan" velocity */
              _scan_velocity = plist_mode->scan_velocity;
              /* Check for min/max values and add to average - always "positive" - ONLY during histogramming */
              if (_hist_on) {
                itmp = (int) plist_mode->calc_src_rotation - plist_mode->encoder_rotation;
                if (itmp < 0) itmp *= -1;
                if (itmp > (_steps_per_rev / 2)) {
                  itmp = (_steps_per_rev - itmp);
                }
                if ((itmp < _min_enc_diff) && 
                    (plist_mode->encoder_axial < plist_mode->revs_per_scan) && 
                    (plist_mode->encoder_axial > 0)) {
                  _min_enc_diff = itmp;
                  _min_enc_diff_time = plist_mode->time_mark;
                }
                if ((itmp > _max_enc_diff) && 
                    (plist_mode->encoder_axial < plist_mode->revs_per_scan) && 
                    (plist_mode->encoder_axial > 0)) {
                  _max_enc_diff = itmp;
                  _max_enc_diff_time = plist_mode->time_mark;
                }
                /* Add to "average" and "square" */
                _tot_enc_diff += (int64_t) itmp;
                _sq_enc_diff += ((int64_t) itmp * (int64_t) itmp);
                _hist_enc_counter++;
              }
              _enc_counter++;            /* Bump encoder count */
              if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB) && (plist_mode->time_mark > SINGLES_PROB_TIME)) {
                fprintf(_debug_ptr, " Time mark: %d   Rotating encoder  hist: %d   tx_ay: %d  tx_ax: %d  Encoder: %d   Prev: %d\n", 
                                    plist_mode->time_mark, _hist_on, 
                                    _tx_ay, _tx_ax, 
                                    plist_mode->encoder_position, plist_mode->prev_encoder_position);
              }
              if (_txsrc_ptr && (_enc_out_cnt >= NEXT_SRC_COUNT)) { 
                fprintf(_txsrc_ptr, " Rotating encoder:  %d %d   %d %d   %d %d   %d %d   %d %d (%d have occurred)\n", 
                                    _cur_time, _hist_on, 
                                    plist_mode->src_axial, plist_mode->src_rotation, 
                                    (int) plist_mode->calc_src_axial, (int) plist_mode->calc_src_rotation, 
                                    plist_mode->calc_encoder_axial, plist_mode->calc_encoder_rotation, 
                                    _tx_axial, (int) _tx_rot, 
                                    NEXT_SRC_COUNT);
                _enc_out_cnt = 0;      
              } else _enc_out_cnt++;
            }
            break;
          case Source_Position_Event:        /* Source axial pos and rotation */
            cur_axial = plist_mode->src_axial;
            cur_rot = plist_mode->src_rotation;
            /* Save the "previous" pt source info for "future" calculations */
            _tm2_tx_time = _tm1_tx_time;
            _tm2_tx_axial =_tm1_tx_axial;
            _tm2_tx_rot = _tm1_tx_rot;
            _tm1_tx_time = _tm0_tx_time;
            _tm1_tx_axial =_tm0_tx_axial;
            _tm1_tx_rot = _tm0_tx_rot;
            /* Save these as t(0) measurements */
            _tm0_tx_time = _cur_time;
            _tm0_tx_axial = cur_axial;
            _tm0_tx_rot = cur_rot;
            /* Calculate the rate of change (in msecs) */
            rtmp = (float) (_tm0_tx_time - _tm1_tx_time);
            /* Output current "calculated" and "measured" position */
            /*
            if (_hist_on)  {
              if (_txsrc_ptr && (_meas_out_cnt >= NEXT_SRC_COUNT)) {
                fprintf(_txsrc_ptr, " %d %d %d %d %d %d %f %f (%d have occurred)\n", 
                                    _cur_time, _tx_axial, (int) _tx_rot, _tx_head, _tx_ax, _tx_ay, 
                                    _tx_velocity, _tx_accel, NEXT_SRC_COUNT);
                _meas_out_cnt = 0;        
              } else _meas_out_cnt++;
            } else {
              if (_txsrc_ptr && (_meas_out_cnt >= NEXT_SRC_COUNT)) {
                fprintf(_txsrc_ptr, " -1 %d %d %d %f %f (%d have occurred)\n", 
                  _cur_time, _tx_axial, (int) _tx_rot, _tx_velocity, _tx_accel, NEXT_SRC_COUNT);
                _meas_out_cnt = 0;        
              } else _meas_out_cnt++; 
            }
            */
            if (_bin_txcalc_ptr) {
              itmp = (int) _tx_rot;
              fwrite((char *) &_cur_time, sizeof(int), 1, _bin_txcalc_ptr);
              fwrite((char *) &_tx_axial, sizeof(int), 1, _bin_txcalc_ptr);
              fwrite((char *) &itmp, sizeof(int), 1, _bin_txcalc_ptr);
            }
            if (_bin_txsrc_ptr) {
              fwrite((char *) &_cur_time, sizeof(int), 1, _bin_txsrc_ptr);
              fwrite((char *) &cur_axial, sizeof(int), 1, _bin_txsrc_ptr);
              fwrite((char *) &cur_rot, sizeof(int), 1, _bin_txsrc_ptr);
            }
            if (_txsrc_ptr && (_meas_out_cnt >= NEXT_SRC_COUNT)) {
              fprintf(_txsrc_ptr, " Measured: %d %d   %d %d   %d %d   %d %d   %d %d  %f (%d have occurred)\n", 
                                  _cur_time, _hist_on, 
                                  cur_axial, cur_rot, 
                                  (int) plist_mode->calc_src_axial, (int) plist_mode->calc_src_rotation,  
                                  plist_mode->calc_encoder_axial, plist_mode->calc_encoder_rotation, 
                                  _tx_axial, (int) _tx_rot, plist_mode->src_velocity, 
                                  NEXT_SRC_COUNT);
              _meas_out_cnt = 0;        
            } else _meas_out_cnt++;
            /* If there's no returned velocity, read the current position */
            if ((_use_encoder != Rotating_Encoder) && 
                (_ignore_optical || (plist_mode->encoder_velocity == 0L))) {
              /* Save these as t(0) measurements for calculations */
              _tc0_tx_time = _cur_time;
              _tx_axial = cur_axial;
              _tx_rot = (float) cur_rot;
              /* Get axial crystal value */
              //rtmp = (((float) cur_axial * _mm_per_rev) / _axial_pitch) + DEL_TX;
              rtmp = (((float) cur_axial * _mm_per_rev) / _axial_pitch);
              _tx_ay_f = rtmp;                  /* Axial crystal, as a float */
              // DFN 12/02/04  Check for "fixed" axial pt src
              if (_fixed_tx_ay >= 0.0F) _tx_ay_f = _fixed_tx_ay;
              _tx_ay = (int) _tx_ay_f;
              /* Get the head position */
              if (cur_rot < (_steps_per_rev / 2)) _tx_head = 0;
              else _tx_head = 1; 
              /* Get transaxial crystal value */
              rtmp = (((float) cur_rot / (float) _steps_per_rev) * 
                      (float) _crys_per_ring) + 
                      (float) _intrinsic_crystal_offset;
              _tx_ax = (int) rtmp % _crys_per_ring;
              itmp = (int) rtmp;
              _tx_offset = rtmp - (float) itmp;
              /* Check for histogramming and get point source position */
              if (_hist_on)  {
                if (cur_rot > _max_rot) _max_rot = cur_rot;
              }
              /* if (!_hist_on && (cur_axial == 0) && (cur_rot == 0)) */
              if (!_hist_on && (_acq_mode != ACQ_COIN) && 
                  ((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) && 
                  ((cur_axial >= 0) && (cur_axial < MAX_AXIAL_VAL) && 
                   (_tx_ay < _axial_crys) && (_tx_ay >= 0))) {
                next_rot = (_steps_per_rev / 4);
                rot_dir = 0;
                _tx_time = _elapsed_time;   /* Set TX time */
                /* Check for continuous bed motion and "first" bed position information */
                if (_horiz_cbm_flg) {
                  if (!_horiz_cbm_start && (plist_mode->horiz_bed_counter != 0)) {
                    /* Get current cont. bed plane start times */
                    for (i = 0; i < _tot_Z; i++) {
                      phist_data->cbm_plane_start[i] = _cur_time;
                    }
                    _horiz_cbm_start = TRUE;
                    /* Store the "current" deadtime value as a "starter" */
                    if (phist_data->current_deadtime > 0.0F) {
                      phist_data->deadtime += phist_data->current_deadtime;
                      phist_data->deadtime_samples++;
                    }
                    _hist_on = TRUE;            /* Histogramming "on" */
                  } else if (_horiz_cbm_start) {
                    /* Store the "current" deadtime value as a "starter" */
                    if (phist_data->current_deadtime > 0.0F) {
                      phist_data->deadtime += phist_data->current_deadtime;
                      phist_data->deadtime_samples++;
                    }
                    _hist_on = TRUE;            /* Histogramming "on" */
                  }
                } else {
                  /* Store the "current" deadtime value as a "starter" */
                  if (phist_data->current_deadtime > 0.0F) {
                    phist_data->deadtime += phist_data->current_deadtime;
                    phist_data->deadtime_samples++;
                  }
                  _hist_on = TRUE;            /* Histogramming "on" */
                }
                if (_verbose) {
                  fprintf(stdout, "B ACQ_TX histogramming started at %I64d msecs into data\n", 
                                  _time_counter);
                  if (_debug & DEBUG_PTSRC_POS) {      
                    fprintf(stdout, "      with current axial position %d (crystal %d).\n", 
                                    cur_axial, _tx_ay);
                  }
                }
              } else if (!_hist_on && (_acq_mode != ACQ_COIN) && 
                  (_src_type == TX_LineSrc) && 
                   (cur_axial >= _line_src_begin_rev) && (cur_axial < _line_src_end_rev)) {
                // DFN 09/11/03 NOTE that this assumes TX line src is ONLY rotating in one direction.
                next_rot = (_steps_per_rev / 4);
                rot_dir = 0;
                _tx_time = _elapsed_time;   /* Set TX time */
                /* Check for continuous bed motion and "first" bed position information */
                if (_horiz_cbm_flg) {
                  if (!_horiz_cbm_start && (plist_mode->horiz_bed_counter != 0)) {
                    /* Get current cont. bed plane start times */
                    for (i = 0; i < _tot_Z; i++) {
                      phist_data->cbm_plane_start[i] = _cur_time;
                    }
                    _horiz_cbm_start = TRUE;
                    /* Store the "current" deadtime value as a "starter" */
                    if (phist_data->current_deadtime > 0.0F) {
                      phist_data->deadtime += phist_data->current_deadtime;
                      phist_data->deadtime_samples++;
                    }
                    _hist_on = TRUE;            /* Histogramming "on" */
                  } else if (_horiz_cbm_start) {
                    /* Store the "current" deadtime value as a "starter" */
                    if (phist_data->current_deadtime > 0.0F) {
                      phist_data->deadtime += phist_data->current_deadtime;
                      phist_data->deadtime_samples++;
                    }
                    _hist_on = TRUE;            /* Histogramming "on" */
                  }
                } else {
                  /* Store the "current" deadtime value as a "starter" */
                  if (phist_data->current_deadtime > 0.0F) {
                    phist_data->deadtime += phist_data->current_deadtime;
                    phist_data->deadtime_samples++;
                  }
                  _hist_on = TRUE;            /* Histogramming "on" */
                }
                if (_verbose) {
                  fprintf(stdout, "B ACQ_TX histogramming started at %I64d msecs into data\n", 
                                  _time_counter);
                  if (_debug & DEBUG_PTSRC_POS) {      
                    fprintf(stdout, "      with current axial position %d (crystal %d).\n", 
                                    cur_axial, _tx_ay);
                  }
                }
              } else if (_hist_on && (_acq_mode != ACQ_COIN) && 
                         ((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) && 
                         ((cur_axial > MAX_AXIAL_VAL) || (cur_axial < 0) || 
                          (_tx_ay >= _axial_crys) || (_tx_ay < 0))) {
                _hist_on = FALSE;            /* Histogramming "off" */
                if (_verbose) {
                  fprintf(stdout, "B ACQ_TX histogramming stopped at %I64d msecs into data\n", 
                                  _time_counter);
                  if (_debug & DEBUG_PTSRC_POS) {
                    fprintf(stdout, "      with current axial position %d (crystal %d).\n", 
                                    cur_axial, _tx_ay);
                  }
                } 
              } else if (_hist_on && (_acq_mode != ACQ_COIN) && 
                         (_src_type == TX_LineSrc) && 
                          ((cur_axial < _line_src_begin_rev) || (cur_axial >= _line_src_end_rev))) {
                // DFN 09/22/03 NOTE that this assumes TX line src is rotating in BOTH directions.
                _hist_on = FALSE;            /* Histogramming "off" */
                if (_verbose) {
                  fprintf(stdout, "B ACQ_TX histogramming stopped at %I64d msecs into data\n", 
                                  _time_counter);
                  if (_debug & DEBUG_PTSRC_POS) {
                    fprintf(stdout, "      with current axial position %d (crystal %d).\n", 
                                    cur_axial, _tx_ay);
                  }
                } 
              }
            }
            if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB) && (plist_mode->time_mark > SINGLES_PROB_TIME)) {
              fprintf(_debug_ptr, " Time mark: %d   hist: %d   tx_ay: %d  tx_ax: %d   m_ty: %d  m_tx: %d  cur_y: %d  cur_x: %d\n", 
                                  plist_mode->time_mark, _hist_on, 
                                  _tx_ay, _tx_ax, 
                                  plist_mode->src_axial, plist_mode->src_rotation,
                                  cur_axial, cur_rot);
            }
            /* Calculate "true" position in TIME TAG */
            _ptsrc_cnt++;             /* Bump position cnt */
            break;
          case Source_Scan_Event:
            if (!_got_optical) {
              _revs_per_scan = plist_mode->revs_per_scan;
              _total_scans = plist_mode->total_scans;
              _next_sw = _tx_axial + 1; /* Assumes motion is positive */
              if (_txsrc_ptr) fprintf(_txsrc_ptr, "Scan info: %d %d %d  %I64d\n", 
                      _cur_time, _total_scans, _revs_per_scan, 
                      _tevent_counter);
              _optical_cnt = 0;
              _extra_optical = 0;
              /* Reset the optical switch sensing */
              _reset_optical = TRUE;
              /* Check for line source */
              if (_src_type == TX_LineSrc) {
               /* Beginning rev # at top-dead-center */
               _line_src_begin_rev = plist_mode->calc_encoder_axial + 1;
               /* Ending rev # at motion reversal */
               _line_src_end_rev = _line_src_begin_rev + _revs_per_scan;
              }
              /* if (_time_counter < 20) fprintf(stdout, "Tmark: %x.\n", time_val); */
              if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB) && (plist_mode->time_mark > SINGLES_PROB_TIME)) {
                fprintf(_debug_ptr, " Time mark: %d   Scan info - scans: %d  revs: %d\n", 
                                    plist_mode->time_mark, _total_scans, _revs_per_scan);
              }
            }
            _got_optical = TRUE;
            break;
          case Off_Detectors_Event:
            detector_mask = plist_mode->detector_mask;
            current_seg = plist_mode->current_segment;
            last_seg = plist_mode->previous_segment;
            if (_bin_offdet_ptr) {
                fwrite((char *) &_cur_time, sizeof(int), 1, _bin_offdet_ptr);
                fwrite((char *) &detector_mask, sizeof(int), 1, _bin_offdet_ptr);
                fwrite((char *) &current_seg, sizeof(int), 1, _bin_offdet_ptr);
                fwrite((char *) &last_seg, sizeof(int), 1, _bin_offdet_ptr);
            }
            if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB) && (plist_mode->time_mark > SINGLES_PROB_TIME)) {
              fprintf(_debug_ptr, " Time mark: %d   Detectors off info: %d  %d  %d  %d\n", 
                                  plist_mode->time_mark, _cur_time, detector_mask, current_seg, last_seg);
            }
            if (_txsrc_ptr) {
              fprintf(_txsrc_ptr, "Detectors off info: %d %d    %d  %d  %d\n", 
                   _cur_time, _hist_on, detector_mask, current_seg, last_seg);
              fprintf(_txsrc_ptr, "    %d %d   %d %d   %d %d   %d %d\n", 
                                  plist_mode->src_axial, plist_mode->src_rotation, 
                                  (int) plist_mode->calc_src_axial, (int) plist_mode->calc_src_rotation, 
                                  plist_mode->calc_encoder_axial, plist_mode->calc_encoder_rotation, 
                                  _tx_axial, (int) _tx_rot);
            }
            break;
          case Source_Velocity_Event:
            /* Get velocity value and other info */
            /* Account for potential direction reversal or "startup" - ONLY after optical switch */
            _direction_reversal = plist_mode->direction_reversal;
            /* Get velocity in steps per "tick" */
            _tc_velocity = plist_mode->scan_velocity;
            _tx_velocity = 0.0F;
            /* Save current values as previous */
            _prev_encoder_velocity = plist_mode->prev_encoder_velocity;
            /* Get velocity in steps per sec */
            _encoder_velocity = plist_mode->encoder_velocity;
            // DFN  12/02/04  Changed to support "multiple" repeated velocities being sent
            if (_direction_reversal && plist_mode->velocity_changed && (_encoder_velocity != 0L)) {
              _use_optical = FALSE;
              /* Save the time as t(0) - assumes motion is "stopped" */
              _tc0_tx_time = _cur_time;
              /* Check for debugging pt src position */
              if ((_debug & DEBUG_PTSRC_POS) && 
                  (_cur_pass > 0) && (_cur_pass < (2 * _total_scans))) {
                /* Setup for output of pt src dynamics */
                _new_frame_time = time_val - _start_time; /* Get new frame start */
                _end_of_frame = TRUE;           /* Set "end of frame" flag */
              }
              /* At this point the measured and calculated axial positions 
                   SHOULD be the same */
              if (_tx_axial != _tm0_tx_axial) {
                _axial_errcnt++;
                sprintf(ErrBuf, "Axial position error: %d %d %d  at end of pass %d", 
                                _cur_time, _tm0_tx_axial, _tx_axial, _cur_pass);
                if (_txsrc_ptr) {
                  fprintf(_txsrc_ptr, "%s\n", ErrBuf);
                  fprintf(_txsrc_ptr, "    %d %d   %d %d   %d %d   %d %d\n", 
                                      plist_mode->src_axial, plist_mode->src_rotation, 
                                      (int) plist_mode->calc_src_axial, (int) plist_mode->calc_src_rotation, 
                                      plist_mode->calc_encoder_axial, plist_mode->calc_encoder_rotation, 
                                      _tx_axial, (int) _tx_rot);
                }
                if (_verbose) {
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                }     
              }
              _cur_pass++;
              /* Reset the optical switch sensing */
              _reset_optical = TRUE;
            }
            if (_txsrc_ptr && plist_mode->velocity_changed) { 
              fprintf(_txsrc_ptr, "Velocity: %d %ld %ld %f %f %d %d  %I64d\n", 
                                  _cur_time, _prev_encoder_velocity, _encoder_velocity, 
                                  _tx_velocity, _tx_accel, 
                                  _cur_pass, _end_of_frame, _tevent_counter);
            }
            if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB) && (plist_mode->time_mark > SINGLES_PROB_TIME)) {
              fprintf(_debug_ptr, " Time mark: %d   Source velocity  hist: %d   tx_ay: %d  tx_ax: %d\n", 
                                  plist_mode->time_mark, _hist_on, 
                                  _tx_ay, _tx_ax);
            }
            break;
          case Optical_Switch_Event:
            /* Check for "disabled" optical switch use */
            if (!_ignore_optical) {
              /* Check for "bouncing" optical switch */
              if (plist_mode->optical_sw_counter > 1) {
                itmp = (plist_mode->optical_sw_time - plist_mode->prev_optical_sw_time);
                if (itmp < MIN_OPTICAL_TIME) break;
              }
              /* Optical switch has been located... */
              if ((_reset_optical) || ((_hist_time > (_optical_time + 100)) && 
                  ((_tm0_tx_rot < 700) || (_tm0_tx_rot > 3396)))) {
                _optical_cnt++;
                _reset_optical = FALSE;
                if (_txsrc_ptr) {
                  fprintf(_txsrc_ptr, "At optical switch: %d %d     %d %f mrot:%d %d %d  %I64d\n", 
                                      _cur_time, _hist_on, 
                                      _tx_axial, _tx_rot, 
                                      _tm0_tx_rot, _next_sw, _optical_cnt, 
                                      _tevent_counter);
                  fprintf(_txsrc_ptr, "    %d %d   %d %d   %d %d   %d %d\n", 
                                      plist_mode->src_axial, plist_mode->src_rotation, 
                                      (int) plist_mode->calc_src_axial, (int) plist_mode->calc_src_rotation, 
                                      plist_mode->calc_encoder_axial, plist_mode->calc_encoder_rotation, 
                                      _tx_axial, (int) _tx_rot);
                }
                if (!((_use_encoder != Src_Measured_Encoder) && 
                      (_use_encoder != No_Other_Encoder_Present) && (_enc_counter > 2))) {
                  _tx_axial = (int) plist_mode->calc_src_axial;
                  _tx_rot = plist_mode->calc_src_rotation;
                }
                /* Save the time as t(0) - assumes motion is "started" */
                _tx0_axial = _tx_axial;
                _tc0_tx_time = _cur_time;
                _optical_time = _hist_time;
              } else  {
                if (_txsrc_ptr) {
                  fprintf(_txsrc_ptr, "Extra optical switch: %d %d    %d %f mrot:%d %d %d  %I64d\n", 
                                      _cur_time, _hist_on, 
                                      _tx_axial, _tx_rot, 
                                      _tm0_tx_rot, _next_sw, _optical_cnt, 
                                      _tevent_counter);
                  fprintf(_txsrc_ptr, "    %d %d   %d %d   %d %d   %d %d\n", 
                                      plist_mode->src_axial, plist_mode->src_rotation, 
                                      (int) plist_mode->calc_src_axial, (int) plist_mode->calc_src_rotation, 
                                      plist_mode->calc_encoder_axial, plist_mode->calc_encoder_rotation, 
                                      _tx_axial, (int) _tx_rot);
                }
                _extra_optical++;      
              }
              /* Clear direction reversal flag at EVERY optical switch */
              _direction_reversal = plist_mode->direction_reversal;
              /* Get encoder values */
              _encoder_at_optical = plist_mode->encoder_at_optical;
              _encoder_position = plist_mode->encoder_position;
              _encoder_reset = plist_mode->encoder_reset;
              /* Indicate that the optical switch has been located... */
              _use_optical = TRUE;
            }
            if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB) && (plist_mode->time_mark > SINGLES_PROB_TIME)) {
              fprintf(_debug_ptr, " Time mark: %d   Optical switch  hist: %d   tx_ay: %d  tx_ax: %d\n", 
                                  plist_mode->time_mark, _hist_on, 
                                  _tx_ay, _tx_ax);
            }
            break;
          case Encoder_Count_Event:
            // DFN 03/08/05 Added support for rotating encoder from Head 1
            if (_use_encoder != Src_Measured_Encoder) {
              /* Set encoder to "counter" */
              _use_encoder = CC_Encoder_Counter;
              /* Save "old" encoder value and "position" */
              _prev_src_encoder = plist_mode->prev_src_encoder;
              _prev_encoder_position = plist_mode->prev_encoder_position;
              _prev_encoder_time = plist_mode->prev_encoder_time;
              /* Get encoder counter value */
              _src_encoder = plist_mode->src_encoder;
              /* Get current time mark */
              _encoder_time = _cur_time;
              /* Check for encoder reset */
              _encoder_reset = plist_mode->encoder_reset;
              /* Get current axial position AT "reset" based on "measured" */
              _axial_at_reset = plist_mode->axial_at_reset;
              /* Get current position */
              _encoder_rotation = plist_mode->encoder_rotation;
              _encoder_axial = plist_mode->encoder_axial;
              _encoder_position = plist_mode->encoder_position;
              /* Get current "scan" velocity */
              _scan_velocity = plist_mode->scan_velocity;
              /* Check for min/max values and add to average - always "positive" - ONLY during histogramming */
              if (_hist_on) {
                itmp = (int) plist_mode->calc_src_rotation - plist_mode->encoder_rotation;
                if (itmp < 0) itmp *= -1;
                if (itmp > (_steps_per_rev / 2)) {
                  itmp = (_steps_per_rev - itmp);
                }
                if ((itmp < _min_enc_diff) && (!plist_mode->encoder_reset) && 
                    (plist_mode->encoder_axial < plist_mode->revs_per_scan) && 
                    (plist_mode->encoder_axial > 0)) {
                  _min_enc_diff = itmp;
                  _min_enc_diff_time = plist_mode->time_mark;
                }
                if ((itmp > _max_enc_diff) && (!plist_mode->encoder_reset) && 
                    (plist_mode->encoder_axial < plist_mode->revs_per_scan) && 
                    (plist_mode->encoder_axial > 0)) {
                  _max_enc_diff = itmp;
                  _max_enc_diff_time = plist_mode->time_mark;
                }
                /* Add to "average" and "square" */
                _tot_enc_diff += (int64_t) itmp;
                _sq_enc_diff += ((int64_t) itmp * (int64_t) itmp);
                _hist_enc_counter++;
              }
              _enc_counter++;            /* Bump encoder count */
              if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB) && (plist_mode->time_mark > SINGLES_PROB_TIME)) {
                fprintf(_debug_ptr, " Time mark: %d   Encoder counter  hist: %d   tx_ay: %d  tx_ax: %d  Encoder: %d   Prev: %d\n", 
                                    plist_mode->time_mark, _hist_on, 
                                    _tx_ay, _tx_ax, 
                                    plist_mode->encoder_position, plist_mode->prev_encoder_position);
              }
              if (_txsrc_ptr && (_enc_out_cnt >= NEXT_SRC_COUNT)) { 
                fprintf(_txsrc_ptr, " Encoder:  %d %d   %d %d   %d %d   %d %d   %d %d (%d have occurred)\n", 
                                    _cur_time, _hist_on, 
                                    plist_mode->src_axial, plist_mode->src_rotation, 
                                    (int) plist_mode->calc_src_axial, (int) plist_mode->calc_src_rotation, 
                                    plist_mode->calc_encoder_axial, plist_mode->calc_encoder_rotation, 
                                    _tx_axial, (int) _tx_rot, 
                                    NEXT_SRC_COUNT);
                _enc_out_cnt = 0;      
              } else _enc_out_cnt++;
            }
            break;
          case Gate_Event:              /* Gating */
            /* Wait for first time mark */
            if (_time_counter != 0L) {
              // DFN 04/14/03 Modified to use gate bins
              /* Get the "new" gate value */
              gate_value = plist_mode->gate;
              /* Is gating enabled and is this a gate that we're watching */
              if (_use_gating && (gate_value < _available_gates)) {
                if (_gate_used[gate_value]) {
                  /* Get "new" cycle time - this would be a running average */
                  itmp = plist_mode->gate_cycle_time;
                  /* Do we need to "lookahead"? */
                  if ((itmp != 0) && (
                      (_gate_min_cycle[gate_value] >= 0) || (_gate_max_cycle[gate_value] >= 0))) {
                    /* Find the current gate input and then get the time to next gate input */
                    if (_pgate_info[gate_value] == NULL) {
                      /* Check for valid listmode pointer */
                      if (_pgate_info[gate_value] == NULL) {
                        sprintf(ErrBuf, "Error with gating listmode data file structure pointer.");
                        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                        fprintf(stderr, "%s\n", ErrBuf);
                        return(FAILURE);
                      }
                    }
                    /* Set current gating listmode data file structure pointer */
                    pgate_list = _pgate_info[gate_value]->plist_mode;
                    /* Check for valid listmode pointer */
                    if (pgate_list == NULL) {
                      sprintf(ErrBuf, "Error with gating listmode structure pointer.");
                      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                      fprintf(stderr, "%s\n", ErrBuf);
                      return(FAILURE);
                    }
                    /* Find current gate cycle, may actually be there already */
                    ErrStr = NULL;              /* Clear, just in case */
                    search_event = pgate_list->current_event;
                    gate_time = pgate_list->time_mark;
                    search_flg = TRUE;
                    while ((ErrStr == NULL) && (search_event != List_EOF_Event) && 
                           search_flg) {
                      /* Namely, you keep reading the file until you get to this same point */
                      if ((gate_time == time_val) && (search_event == Gate_Event) && 
                          (gate_value == pgate_list->gate)) {
                        search_flg = FALSE;             /* Found it!!! */
                      } else {
                        ErrStr = Get_List_Mode_Event(_pgate_info[gate_value]);
                        search_event = pgate_list->current_event;
                        gate_time = pgate_list->time_mark;
                      }
                    }
                    /* On any error, return, we're done */
                    if ((ErrStr != NULL) || (search_event == List_EOF_Event)) {
                      return(FAILURE);
                    }
                    /* Gating search is now at the current gate, find the "next" gate and get cycle */
                    ErrStr = Get_List_Mode_Event(_pgate_info[gate_value]);
                    search_event = pgate_list->current_event;
                    gate_time = pgate_list->time_mark;
                    search_flg = TRUE;
                    while ((ErrStr == NULL) && (search_event != List_EOF_Event) && 
                           search_flg) {
                      /* Namely, you keep reading the file until you get to the "next" gate cycle */
                      if ((search_event == Gate_Event) && (gate_value == pgate_list->gate)) {
                        search_flg = FALSE;             /* Found it!!! */
                      } else {
                        ErrStr = Get_List_Mode_Event(_pgate_info[gate_value]);
                        search_event = pgate_list->current_event;
                        gate_time = pgate_list->time_mark;
                      }
                    }
                    /* On any error, return, we're done */
                    if ((ErrStr != NULL) || (search_event == List_EOF_Event)) {
                      return(FAILURE);
                    }
                    /* Got the next gate cycle, get cycle time */
                    if (pgate_list->gate_cycle_time == 0) {
                      itmp = 0;                         /* No gate signal, so just do as before */
                    } else {
                      /* Get upcoming gate cycle time */
                      itmp = gate_time - time_val;
                      /* Is the time outside the range? */
                      if (((itmp < _gate_min_cycle[gate_value]) && 
                           (_gate_min_cycle[gate_value] >= 0)) || 
                          ((itmp > _gate_max_cycle[gate_value]) && 
                           (_gate_max_cycle[gate_value] >= 0))) itmp = 0;
                    }
                  }
                  /* Check for signal to stop gating */
                  if (itmp == 0) {
                    /* Ooops, lost gating signal, stop it all */
                    _gate_found[gate_value] = FALSE;
                    _all_gates_found = FALSE;
                    _hist_on = FALSE;
                  } else {
                    /* Save important info */
                    _gate_found[gate_value] = TRUE;
                    /* Save gate cycle time */
                    _gate_cycle_time[gate_value] = itmp;
                    /* Calculate gate bin times */
                    rtmp = (float) itmp / (float) _gate_bins[gate_value];
                    _gate_bin_time[gate_value] = rtmp;
                    _gate_start_time[gate_value] = (float) _cur_time + 
                                                    _gate_bin_time[gate_value];
                    _next_gate_bin_time[gate_value] = (int) _gate_start_time[gate_value];
                    _cur_gate_bin[gate_value] = 0;  /* Clear current gate bin */
                    /* Set gate found status */
                    _gate_found[gate_value] = TRUE;
                    _all_gates_found = TRUE;
                    for (i = 0; i < _available_gates; i++) {
                      /* Check to see if gate is used */
                      if (_gate_used[i]) _all_gates_found &= _gate_found[i];
                    }
                    /* Check for all gates having been found */
                    if (_all_gates_found) {
                      /* Clear gate bin value */
                      _cur_gating_bin = 0;
                      itmp = 1;
                      /* Find current gating bin */
                      for (i = 0; i < _available_gates; i++) {
                        if (_gate_used[i])  {
                          /* "Increment" gating bin value */
                          _cur_gating_bin += (_cur_gate_bin[i] * itmp);
                          itmp *= _gate_bins[i];        /* Get bin multiplier */
                        }
                      }
                      _new_gate = TRUE;         /* Set "new gate" */
                      /* Check for continuous bed motion and "first" bed position information */
                      if (_horiz_cbm_flg) {
                        if (!_horiz_cbm_start && (plist_mode->horiz_bed_counter != 0)) {
                          /* Get current cont. bed plane start times */
                          for (i = 0; i < _tot_Z; i++) {
                            phist_data->cbm_plane_start[i] = _cur_time;
                          }
                          _horiz_cbm_start = TRUE;
                          /* Store the "current" deadtime value as a "starter" */
                          if (phist_data->current_deadtime > 0.0F) {
                            phist_data->deadtime += phist_data->current_deadtime;
                            phist_data->deadtime_samples++;
                          }
                          _hist_on = TRUE;            /* Histogramming "on" */
                        } else if (_horiz_cbm_start) {
                          /* Store the "current" deadtime value as a "starter" */
                          if (phist_data->current_deadtime > 0.0F) {
                            phist_data->deadtime += phist_data->current_deadtime;
                            phist_data->deadtime_samples++;
                          }
                          _hist_on = TRUE;            /* Histogramming "on" */
                        }
                      } else {
                        /* Store the "current" deadtime value as a "starter" */
                        if (phist_data->current_deadtime > 0.0F) {
                          phist_data->deadtime += phist_data->current_deadtime;
                          phist_data->deadtime_samples++;
                        }
                        _hist_on = TRUE;            /* Histogramming "on" */
                      }
                    }
                  }
                }
              }
            }
            break;
          case Gantry_Temperature_Event:
            /* Check temperature sensor value and save if valid */
            if ((plist_mode->gantry_temperature_sensor >= 0) && 
                (plist_mode->gantry_temperature_sensor < _temperature_sensors)) {
              phist_data->temperatures[plist_mode->gantry_temperature_sensor] += 
                        plist_mode->gantry_temperature;
              phist_data->temperature_samples[plist_mode->gantry_temperature_sensor]++;
              _temperatures_present = TRUE;        /* Flag indicating temperature measurements */
            } else {
              sprintf(ErrBuf, "Invalid gantry temperature sensor in listmode data: %d.", 
                              plist_mode->gantry_temperature_sensor);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
            }
            break;
          case Prompt_Event:
          case Delay_Event:
            /* Store current event type - a prompt or delay */
            if (current_event == Prompt_Event) {
              _current_event = 1;
              _rcved_prompts++;
            } else {
              _current_event = 0;
              _rcved_delays++;
            }
            /* Get A detector location */
            _ax_head = plist_mode->a_head;
            _ax_crys = plist_mode->ax_crys;
            _ay_crys = plist_mode->ay_crys;
            /* Get B detector location */
            _bx_head = plist_mode->b_head;
            _bx_crys = plist_mode->bx_crys;
            _by_crys = plist_mode->by_crys;
        
            /* Adjust the crystal positions for rotation and/or partial acquisition */
            if (_x_crys_offset != 0) {
              itmp = _ax_crys + _x_crys_offset;         /* Adjust A crystal */
              if (itmp < 0) itmp += _crys_per_ring;
              _ax_crys = itmp % _crys_per_ring;
              itmp = _bx_crys + _x_crys_offset;         /* Adjust B crystal */
              if (itmp < 0) itmp += _crys_per_ring;
              _bx_crys = itmp % _crys_per_ring;
            }
            
            /* Check for min/max values */
            if (_ax_crys > _max_x_crys) _max_x_crys = _ax_crys;
            if (_ax_crys < _min_x_crys) _min_x_crys = _ax_crys;
            if (_ay_crys > _max_y_crys) _max_y_crys = _ay_crys;
            if (_ay_crys < _min_y_crys) _min_y_crys = _ay_crys;
            if (_bx_crys > _max_x_crys) _max_x_crys = _bx_crys;
            if (_bx_crys < _min_x_crys) _min_x_crys = _bx_crys;
            if (_by_crys > _max_y_crys) _max_y_crys = _by_crys;
            if (_by_crys < _min_y_crys) _min_y_crys = _by_crys;
            /* Check for out of range crystal values */
            if ((_ax_crys < 0) || (_ax_crys >= _crys_per_ring) || 
                (_ay_crys < 0) || (_ay_crys >= _axial_crys) || 
                (_bx_crys < 0) || (_bx_crys >= _crys_per_ring) || 
                (_by_crys < 0) || (_by_crys >= _axial_crys)) {
              if (_verbose) {
                fprintf(stderr, "\nInvalid crystal value: \n");
                fprintf(stderr, "   A crystal: Head: %d   X: %d  Y: %d.\n",
                            _ax_head, _ax_crys, _ay_crys);
                fprintf(stderr, "   B crystal: Head: %d   X: %d  Y: %d.\n",
                            _bx_head, _bx_crys, _by_crys);
                fprintf(stderr, "At byte %I64d in listmode file.\n", _tbyte_counter);        
                /* Check which packet we're working with */
                if (_packet_type == PACKET_64) {
                  fprintf(stderr, "     Current packet: (lsb packet): %x %x %x %x \n", 
                                  (int) ew_64->msb0, (int) ew_64->byte0_2, 
                                  (int) ew_64->byte0_1, (int) ew_64->byte0_0);
                  fprintf(stderr, "                     (msb packet): %x %x %x %x \n", 
                                (int) ew_64->msb1, (int) ew_64->byte1_2, 
                                (int) ew_64->byte1_1, (int) ew_64->byte1_0);
                } else {
                  /*
                  fprintf(stderr, "     Current packet: %x %x %x %x %x %x \n",
                                  (int) ew_48->msb, (int) ew_48->byte_4, 
                                  (int) ew_48->byte_3, (int) ew_48->byte_2, 
                                  (int) ew_48->byte_1, (int) ew_48->byte_0);
                  */
                  fprintf(stderr, "     Created 64-bit packet from 48-bit packet: (lsb packet): %x %x %x %x \n", 
                                  (int) ew_64->msb0, (int) ew_64->byte0_2, 
                                  (int) ew_64->byte0_1, (int) ew_64->byte0_0);
                  fprintf(stderr, "                     (msb packet): %x %x %x %x \n", 
                                (int) ew_64->msb1, (int) ew_64->byte1_2, 
                                (int) ew_64->byte1_1, (int) ew_64->byte1_0);
                }
              }
            }
        
            _event_counter++;              /* Increment event counter */
            _tevent_counter++;
        
            return(SUCCESS);
            break;
          case Diagnostic_Event:            /* Got a diagnostic event? */
            /* Check for "special" diagnostics */
            switch (plist_mode->diagnostic) {
              case CC_Diag_Position_Query_Done:         /* Motion info "next" */
                //if (_acq_mode == ACQ_SINGLES) _tx_hist_on = FALSE;
                if (_acq_mode == ACQ_SINGLES) _tx_hist_on = TRUE;
                break;
              case CC_Diag_Position_Query_Exit:         /* Past motion info */
                if (_acq_mode == ACQ_SINGLES) _tx_hist_on = TRUE;
                break;
              default:          /* Just move on */
                break;
            }
            break;
          default:
            _unk_tag_counter++;                 /* Increment unknown tag counter */
            break;
        }
        _tevent_counter++;
      } else {
        return(FAILURE);
      }
    }
    

    return(SUCCESS);
}


/* generate_estimated_randoms

     This subroutine generates the estimated randoms for a "prompts-only" sinogram. 
    The randoms are estimated using a technique similar to that described in "Random 
    Coincidence Estimation from Single Event Rates on the Discovery ST PET/CT Scanner", 
    C. Streans, et.al., 2003 IEEE Medical Imaging Conference, Portland, OR, Oct. 2003.
    The randoms estimate for a given LOR is given by:
    
                    Rxy = (((2w + 1) * t) * Sx * Sy) / Tacq
    
    where "Rxy" is the randoms estimate for the LOR between crystals "x" and "y", 
    "w" is the coincidence timing window in time "bins", "t" is the time bin width, 
    "Sx" & "Sy" are the "singles" measured by crystals "x" and "y" respectively during 
    the acquisition, and "Tacq" is the frame acquisition time. Due to "sync" cycles, there 
    is a "loss" at the boundaries. The correction for this is given by:
    
                    Cs = 1.0 - (w * (w + 1)) / (m * (2w + 1))
    
    where "Cs" is the correction term, "w" is the coincidence timing window in time "bins", 
    and "m" is the width of the sync cycle in time "bins". 
    
    NOTE that the "preferred" singles rates would be the individual crystal singles rates 
    at the coincidence determination system.  On R4/P4/F120/F220 systems, only the singles 
    rates at the block level are available. Thus, the prompts and delays rates from the 
    coincidence determination system along with the prompts efficiencies are needed to 
    estimate the randoms. 

*/

int generate_estimated_randoms(pHist_Data phist_data)
{
    int i, j, Errflg, itmp, nprojs, nangs, sino_size, out_sino_size;
    int cpr_d2, nprojs_d2, loop_cnt, max_prompt;
    int window_width, nSegs;
    int *z_elems=NULL, *del_z=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2, axial_offset;
    int span2, ax, ay, bx, by, blk_x, blk_y, bx_start;
    int tot_crys, study_inter_cnt, num_crys_per_blk;
    int r_theta, calc_proj, calc_theta, calc_ring_diff, calc_axis, calc_plane_offset;
    int local_events[2];
    
    int ltmp, num_sinos, tot_sinos, tot_sino_size, sino_ptr, rtn_cnt;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset;
    
    int *crys_hist=NULL, *ltmp_ptr=NULL, *ltmp_ptr0=NULL;
    int *blk_hist=NULL, *blk_avg=NULL, *bucket_hist=NULL, *geom_profile=NULL;
    
    int64_t delays_exp_cnt, cur_delays_cnt, tmp_delays_cnt, prev_delays_cnt;
    
    int *r_offset=NULL, *theta_offset=NULL, *rt_offset=NULL, *sino_offset=NULL;
    int *ptsrc_corr=NULL, *singles_samples=NULL, *raw_singles_samples=NULL;
    int *deadtime_delays=NULL;
    int *sino=NULL, *off_wind=NULL, *cur_off_wind=NULL;
    int *tmp_ptr=NULL, *tmp_dels=NULL, *dead_ptr=NULL;
    int *tmp_scat=NULL, *tmp_scat_dels=NULL;
    
    float rtmp, savg, gating_factor, decay_factor, min_crys_singles;
    float low_count_scaler, edge_factor, timing_factor;
    float hist_fract, loss_factor, delays_factor;
    float delays_scaler, prev_scaler, tmp_scaler, err;
    float frame_duration;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL, *cur_sino=NULL;
    float *crys_avg=NULL, *crys_inter=NULL, *fcrys_hist=NULL, *fblk_hist=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    float *axial_prompt=NULL, *axial_delay=NULL, *axial_delay_prompt=NULL;
    
    double del_t;
    time_t t0, t1;
    
    char str0[STRLEN], ErrBuf[STRLEN];
    
    FILE *fptr;
    
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    
    
    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;

    /* Get some useful constants */
    cpr_d2 = _crys_per_ring / 2;              /* One head's worth of crystals */
    span2 = _span / 2;                      /* "half" of span */
    
    nprojs = _study_projs;                     /* Get # of projection elements */
    nprojs_d2 = nprojs / 2;                     /*  and 1/2 of them */
    del_trim = (_crys_per_ring - nprojs) / 2; /*   and # of "trim" elements */
    nangs = _def_angles;                     /*   and # of transaxial angles */
    sino_size = nangs * nprojs;              /*   sinogram size */
    /* Check for remapping */
    if (_remap) out_sino_size = _remap_sino_size;
    else out_sino_size = sino_size;
    //fprintf(stdout, "Nprojs: %d  nangs: %d   sino_size: %d.\n", 
    //        nprojs, nangs, sino_size);
            
    tot_crys = _crys_per_ring * _axial_crys;  /* Total number of crystals */
    /* Number of crystals per block */
    num_crys_per_blk = (_axial_crys_per_blk * _trans_crys_per_blk);
    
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
    
    sprintf(ErrBuf, "Generating randoms estimate from singles rates.");
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    sprintf(ErrBuf, "  Listmode data contained %I64d histogrammed and %I64d unhistogrammed delays", 
                    _delay_counter, _unhist_delay_counter);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    sprintf(ErrBuf, "      with CC reporting %I64d delays.", 
                    _delay_counts_total);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    /* Just in case, store "mean" value for each block and "reset" them */
    for (i = 0; i < _tot_blks; i++) {
      if (singles_samples[i] > 0) {
        /* Get the average singles rate based on # of samples */
        singles[i] = singles[i] / (float) singles_samples[i];
        /* Reset the count */
        singles_samples[i] = 1;
      }
    }
    
    /* Setup the "float" crystal efficiency histograms */
    fcrys_hist = (float *) malloc((unsigned int) tot_crys * sizeof(float));
    if (fcrys_hist == NULL) {
      sprintf(ErrBuf, " Memory allocation error for float crystal efficiency histogram: %ul bytes.", 
              ((unsigned int) tot_crys * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      return(FAILURE);     
    }
    
    /* Clear "float" crystal and block efficiency histogram */
    fzero(fcrys_hist, tot_crys);
    izero(blk_hist, tot_crys);
    
    /* Get "block" efficiency histogram */
    ltmp = 0L;
    for (ay = 0; ay < _axial_crys; ay++) {
      /* Get axial block crystal offset */
      by = (ay % _axial_crys_per_blk) * _trans_crys_per_blk;
      itmp = ay * _crys_per_ring;
      for (ax = 0; ax < _crys_per_ring; ax++) {
        /* Get transaxial block crystal */
        bx = ax % _trans_crys_per_blk;
        blk_hist[by + bx] += crys_hist[itmp + ax];
        ltmp += crys_hist[itmp + ax];
      }
    }
    /* Get the average for the "block" efficiency */
    //savg = (float) ltmp / (float) num_crys_per_blk;
    savg = (float) ltmp;
    if (savg > 0.0F) savg = (1.0F / savg);
    else savg = 1.0F;
    /* Use "block" efficiency to produce crystal  "randoms" efficiency */
    for (ay = 0; ay < _axial_crys; ay++) {
      /* Get axial block and crystal offsets */
      by = (ay % _axial_crys_per_blk) * _trans_crys_per_blk;
      blk_y = (ay / _axial_crys_per_blk) * _num_trans_blks;
      itmp = ay * _crys_per_ring;
      for (ax = 0; ax < _crys_per_ring; ax++) {
        /* Get transaxial block and crystal */
        bx = ax % _trans_crys_per_blk;
        blk_x = ax / _trans_crys_per_blk;
        fcrys_hist[itmp + ax] = (float) blk_hist[by + bx] * savg;
      }
    }
    /* Use "block" efficiency and "valids" rates to produce "randoms" rates efficiency */
    min_crys_singles = LARGEF;
    for (ay = 0; ay < _axial_crys; ay++) {
      /* Get axial block and crystal offsets */
      by = (ay % _axial_crys_per_blk) * _trans_crys_per_blk;
      blk_y = (ay / _axial_crys_per_blk) * _num_trans_blks;
      itmp = ay * _crys_per_ring;
      for (ax = 0; ax < _crys_per_ring; ax++) {
        /* Get transaxial block and crystal */
        bx = ax % _trans_crys_per_blk;
        blk_x = ax / _trans_crys_per_blk;
        fcrys_hist[itmp + ax] *= singles[blk_y + blk_x];
        if ((fcrys_hist[itmp + ax] < min_crys_singles) && (fcrys_hist[itmp + ax] > 0.0F)) {
          min_crys_singles = fcrys_hist[itmp + ax];
        }
        tmp_scaler = fcrys_hist[itmp + ax] * RANDOMS_FACTOR;
        crys_hist[itmp + ax] = (int) tmp_scaler;
      }
    }
    
    /* Now output the randoms efficiencies, if needed */
    if (_debug & DEBUG_GEN_RANDOMS) {
      strcpy(str0, _base_output_filename);
      strcat(str0, "_randoms_efficiencies.eff");
      /* Open the file by just doing a write with "wb" or "ab+" */
      if (_frame_count == 0) {
        fptr = fopen(str0, "wb");     /* Open the file */
      } else {
        fptr = fopen(str0, "ab+");     /* Open the file */
      }
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening randoms efficiency file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free allocated memory */
        if (fcrys_hist != NULL) free((void *) fcrys_hist);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing randoms efficiency data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _axial_crys; i++) {
        /* Output each ring */
        rtn_cnt = fwrite(&crys_hist[i * _crys_per_ring], sizeof(int), 
                         _crys_per_ring, fptr);
        if (rtn_cnt != _crys_per_ring) {
          sprintf(ErrBuf, "Error writing randoms efficiency file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Free allocated memory */
          if (fcrys_hist != NULL) free((void *) fcrys_hist);
          fclose(fptr);
          return(FAILURE);
        }
      }
      fclose(fptr);
    }
    
    /* Get scaling factors */
    frame_duration = (float) _cur_time / _time_ticks;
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
    frame_duration = (frame_duration / gating_factor);
    rtmp = (_timing_window / _timing_bin_size);
    window_width = (int) rtmp / 2;
    edge_factor = 1.0F - ((float) (window_width * (window_width + 1)) / 
                          ((_sync_cycle / _timing_bin_size) * (float) ((2 * window_width) + 1)));
    timing_factor = (frame_duration * edge_factor * 
                    (((float) ((2 * window_width) + 1) * _timing_bin_size) * 1.0E-9F));
    /* Find the "count" scale factor based on the "lowest" crystal singles value */
    rtmp = timing_factor * (min_crys_singles * min_crys_singles);
    /* Make minimum count to be "100.0" */
    if (rtmp > 0.0F) low_count_scaler = 100.0F / rtmp;
    else low_count_scaler = RANDOMS_FACTOR;
    /* Adjust timing factor */
    timing_factor *= low_count_scaler;
    
    /* Get pointer to randoms sinogram, check for "norm" */
    if (_output_mode == NormData) {
      cur_sino = fsino;
    } else {
      cur_sino = (float *) &sino[delay_offset];
    }
    /* Clear randoms sinogram */
    for (i = 0; i < _tot_Z; i++) {
      ftmp_ptr = &cur_sino[i * sino_size];
      fzero(ftmp_ptr, sino_size);
    }
    
    /* Generate the randoms based on prompts efficiencies */
    for (ay = 0; ay < _axial_crys; ay++) {
      for (by = ay; by < _axial_crys; by++) {
        for (ax = 0; ax < _crys_per_ring; ax++) {
          /* "Direct" axis needs to process ONLY a "single" set of transaxial LORs */
          if (ay == by) bx_start = ax;
          else bx_start = 0;
          for (bx = bx_start; bx < _crys_per_ring; bx++) {
            /* Do ONLY for different "different" transaxial "buckets" */
            if ((ax / _crys_per_module) != (bx / _crys_per_module)) {
              /* Get the LOR estimate */
              rtmp = timing_factor * (fcrys_hist[(ay * _crys_per_ring) + ax] * 
                                fcrys_hist[(by * _crys_per_ring) + bx]);
              /* Do a "quick" check on the ring difference */
              itmp = ay - by;
              if ((itmp <= _max_rd) && (-itmp <= _max_rd)) {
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
                      cur_sino[sino_ptr + r_theta] += rtmp;
                      _delay_counter += (int64_t) rtmp;     /* Increment delays count */
                    }
                  } else {      /* Unhistogrammed random */
                    /* Increment unhistogramm randoms count */
                    _unhist_delay_counter += (int64_t) rtmp;
                  }
                } else {        /* Unhistogrammed random */
                  /* Increment unhistogramm randoms count */
                  _unhist_delay_counter += (int64_t) rtmp;
                }
              } else {          /* Unhistogrammed random */
                /* Increment unhistogramm randoms count */
                _unhist_delay_counter += (int64_t) rtmp;
              }
            }
          } 
        }
      }
    }
    
    /* Get the "loss" factor of prompts between listmode data and coincidence determination */
    if (_prompt_counts_total > 0L) {
      loss_factor = (float) (_unhist_prompt_counter + _prompt_counter) / (float) _prompt_counts_total;
    } else {
      loss_factor = 1.0F;
    }
    /* Scale the randoms sinogram to match coincidence measurements */
    hist_fract = 1.0F;
    if ((_unhist_delay_counter + _delay_counter) > 0L) {
      hist_fract = (float) _delay_counter / (float) (_unhist_delay_counter + _delay_counter);
    }
    /* Adjust histogrammed randoms fraction for losses */
    delays_factor = loss_factor * hist_fract;
    if (_verbose) {
      sprintf(ErrBuf, "Delays: %I64d   %I64d  histogrammed delays fraction: %f  and delays factor: %f.", 
                    _delay_counter, _unhist_delay_counter, hist_fract, delays_factor);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    }
    rtmp = delays_factor * (float) _delay_counts_total;
    delays_exp_cnt = (int64_t) rtmp;
    /* Find the current "total" randoms, MUST include multipliers */
    cur_delays_cnt = 0L;
    for (i = 0; i < _tot_Z; i++) {
      ftmp_ptr = &cur_sino[i * sino_size];
      for (j = 0; j < sino_size; j++) {
        //rtmp = timing_factor * ftmp_ptr[j];
        rtmp = ftmp_ptr[j];
        cur_delays_cnt += (int64_t) rtmp;
      }
    }
    /* Get "scale" factor */
    if (cur_delays_cnt > 0L) delays_scaler = (float) delays_exp_cnt / (float) cur_delays_cnt;
    else delays_scaler = 1.0F;
    if (_verbose) {
      sprintf(ErrBuf, "Delays: %I64d   CC delays: %I64d   scaler: %g.", 
                    cur_delays_cnt, delays_exp_cnt, delays_scaler);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    }
    /* Find the "maximum" prompt value */
    max_prompt = 0L;
    for (i = 0; i < _tot_Z; i++) {
      /* Get pointer to "prompt" sinogram */
      tmp_ptr = &sino[i * sino_size];
      for (j = 0; j < sino_size; j++) {
        itmp = tmp_ptr[j];
        /* If negative, make it positive */
        if (itmp < 0) itmp *= -1L;
        if (itmp > max_prompt) max_prompt = itmp;
      }
    }
    rtmp = (float) max_prompt * _randoms_scale_factor;
    if (rtmp > (float) MAX_POS_INT32) {
      _randoms_scale_factor = (float) (MAX_POS_INT32 / 2) / (float) max_prompt;
    } else _randoms_scale_factor = SCALE_RANDOMS_FACTOR;
    /* Insure that randoms scale factor > 0.0 */
    if (_randoms_scale_factor <= 0.0F) _randoms_scale_factor = 1.0F;
    /* Find "new" total randoms, MUST include multipliers */
    tmp_delays_cnt = 0L;
    for (i = 0; i < _tot_Z; i++) {
      ftmp_ptr = &cur_sino[i * sino_size];
      for (j = 0; j < sino_size; j++) {
        //rtmp = delays_scaler * timing_factor * ftmp_ptr[j];
        rtmp = delays_scaler * ftmp_ptr[j];
        tmp_delays_cnt += (int64_t) rtmp;
      }
    }
    //if (delays_scaler != 1.0F) {
    if (FALSE) {
      prev_delays_cnt = tmp_delays_cnt;
      prev_scaler = delays_scaler;
      if (tmp_delays_cnt > 0L) err = (float) delays_exp_cnt / (float) tmp_delays_cnt;
      else err = 0.0F;
      /* Check error band */
      if ((err < 1.0F) || (err >= 1.05F)) {
        if (tmp_delays_cnt >= delays_exp_cnt) delays_scaler *= 2.0F;
        else delays_scaler = (delays_scaler / 2.0F);
      }
      /* Keep looping until in range */
      loop_cnt = 0;
      while ((loop_cnt < 64) && ((err < 1.0F) || (err >= 1.05F))) {
        /* Find "new" total randoms, MUST include multipliers */
        tmp_delays_cnt = 0L;
        for (i = 0; i < _tot_Z; i++) {
          ftmp_ptr = &cur_sino[i * sino_size];
          for (j = 0; j < sino_size; j++) {
            //rtmp = delays_scaler * timing_factor * ftmp_ptr[j];
            rtmp = delays_scaler * ftmp_ptr[j];
            tmp_delays_cnt += (int64_t) rtmp;
          }
        }
        /* Get "error" */
        if (tmp_delays_cnt > 0L) err = (float) delays_exp_cnt / (float) tmp_delays_cnt;
        else err = 0.0F;
        tmp_scaler = delays_scaler;
        /* Check error band */
        if ((err < 1.0F) || (err >= 1.05F)) {
          if (tmp_delays_cnt >= prev_delays_cnt) {
            if ((delays_exp_cnt < tmp_delays_cnt) && (delays_exp_cnt < prev_delays_cnt)) {
              delays_scaler = (prev_scaler / 2.0F);
            } else if ((delays_exp_cnt < tmp_delays_cnt) && (delays_exp_cnt > prev_delays_cnt)) {
              delays_scaler = ((prev_scaler + delays_scaler) / 2.0F);
            } else if ((delays_exp_cnt > tmp_delays_cnt)) {
              delays_scaler *= 2.0F;
            }
          } else {
            if ((delays_exp_cnt < tmp_delays_cnt) && (delays_exp_cnt < prev_delays_cnt)) {
              delays_scaler = (delays_scaler / 2.0F);
            } else if ((delays_exp_cnt > tmp_delays_cnt) && (delays_exp_cnt < prev_delays_cnt)) {
              delays_scaler = ((prev_scaler + delays_scaler) / 2.0F);
            } else if ((delays_exp_cnt > prev_delays_cnt)) {
              delays_scaler = (prev_scaler * 2.0F);
            }
          }
          prev_delays_cnt = tmp_delays_cnt;
          prev_scaler = tmp_scaler;
        }
        /* Increment loop counter */
        loop_cnt++;
      }
    }
      
    /* Scale the randoms sinograms and get "new" count */
    cur_delays_cnt = 0L;
    for (i = 0; i < _tot_Z; i++) {
      ftmp_ptr = &cur_sino[i * sino_size];
      for (j = 0; j < sino_size; j++) {
        //rtmp = delays_scaler * timing_factor * ftmp_ptr[j];
        rtmp = delays_scaler * ftmp_ptr[j];
        ftmp_ptr[j] = rtmp;
        cur_delays_cnt += (int64_t) rtmp;
      }
    }
    
    /* Now output the randoms "sinogram", if needed */
    if (_debug & DEBUG_GEN_RANDOMS) {
      strcpy(str0, _base_output_filename);
      strcat(str0, "_randoms.scn");
      /* Open the file by just doing a write with "wb" or "ab+" */
      if (_frame_count == 0) {
        fptr = fopen(str0, "wb");     /* Open the file */
      } else {
        fptr = fopen(str0, "ab+");     /* Open the file */
      }
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening randoms sinogram file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Free allocated memory */
        if (fcrys_hist != NULL) free((void *) fcrys_hist);
        return(FAILURE); 
      }
      sprintf(ErrBuf, "Writing randoms sinogram data - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _tot_Z; i++) {
        /* Output each plane, it's a float one */
        ftmp_ptr = &cur_sino[i * sino_size];
        rtn_cnt = fwrite(ftmp_ptr, sizeof(float), sino_size, fptr);
        if (rtn_cnt != sino_size) {
          sprintf(ErrBuf, "Error writing randoms sinogram file - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Free allocated memory */
          if (fcrys_hist != NULL) free((void *) fcrys_hist);
          fclose(fptr);
          return(FAILURE);
        }
      }
      fclose(fptr);
    }
      
    /* Now "integer'ize" the randoms and scale both prompt/randoms appropriately */
    cur_delays_cnt = 0L;
    savg = 0.0F;
    for (i = 0; i < _tot_Z; i++) {
      /* Scale the prompts */
      tmp_ptr = &sino[i * sino_size];
      for (j = 0; j < sino_size; j++) {
        //rtmp = delays_scaler * timing_factor * ftmp_ptr[j];
        rtmp = (float) tmp_ptr[j] * _randoms_scale_factor;
        tmp_ptr[j] = (int) rtmp;
      }
      /* Now scale and "integer'ize" the randoms, if a "norm", subtract and "zero" it */
      if (_output_mode == NormData) {
        ftmp_ptr = &cur_sino[i * sino_size];
        tmp_ptr = &sino[i * sino_size];
        for (j = 0; j < sino_size; j++) {
          //rtmp = delays_scaler * timing_factor * ftmp_ptr[j];
          rtmp = ftmp_ptr[j];
          savg += rtmp;
          cur_delays_cnt += (int64_t) rtmp;
          /* Check for "dwell" calculation */
          if (_acq_mode == ACQ_COIN) {
            rtmp *= _randoms_scale_factor;
          } else {
            rtmp *= (_randoms_scale_factor * DWELL_FACTOR);
          }
          tmp_ptr[j] -= (int) rtmp;
          ftmp_ptr[j] = 0.0F;
        }
      } else {
        ftmp_ptr = &cur_sino[i * sino_size];
        tmp_ptr = (int *) &cur_sino[i * sino_size];
        for (j = 0; j < sino_size; j++) {
          //rtmp = delays_scaler * timing_factor * ftmp_ptr[j];
          rtmp = ftmp_ptr[j];
          savg += rtmp;
          cur_delays_cnt += (int64_t) rtmp;
          /* Check for "dwell" calculation */
          if (_acq_mode == ACQ_COIN) {
            rtmp *= _randoms_scale_factor;
          } else {
            rtmp *= (_randoms_scale_factor * DWELL_FACTOR);
          }
          tmp_ptr[j] = (int) rtmp;
        }
      }
    }
    
    /* Store randoms count and get "unhistogrammed" randoms count */
    //_delay_counter = cur_delays_cnt;
    _delay_counter = (int64_t) savg;
    /* Adjust for losses */
    rtmp = 0.0F;
    //if (_prompt_counter > 0L) {
    //  rtmp = ((float) ((_unhist_prompt_counter + _prompt_counter) / (float) _prompt_counter) - 1.0F) * 
    //         (float) _delay_counter;
    //}
    if (hist_fract > 0.0F) {
      rtmp = ((float) _delay_counter / hist_fract) - (float) _delay_counter;
    }
    _unhist_delay_counter = (int64_t) rtmp;
    /* Get histogrammed and unhistogrammed trues value */
    _true_counter = _prompt_counter - _delay_counter;
    _unhist_true_counter = _unhist_prompt_counter - _unhist_delay_counter;
    if (_verbose) {
      sprintf(ErrBuf, "Final Delays: %I64d   %I64d  %I64d.", 
                    _delay_counter, _unhist_delay_counter, _unhist_true_counter);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    }
    
    /* Clear array */
    izero(blk_hist, tot_crys);
    /* Free allocated memory */
    if (fcrys_hist != NULL) free((void *) fcrys_hist);
    
    /* Get time for generating randoms histogram */
    time(&t1);
    del_t = difftime(t1, t0);
    sprintf(ErrBuf, " Randoms histogram generating time: %f secs.", del_t);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    return(SUCCESS);
    
}


/* get_dwell_time

      This subroutine runs through the listmode data and generates a dwell time 
     histogram for rotating sources. 

*/

int get_dwell_time(pHist_Data phist_data)
{
    int i, j, Errflg, itmp, cpr_d2, nprojs, nangs, sino_size, nprojs2;
    int nSegs, ssrb_pl, del_off, del_axis;
    int *z_elems=NULL, *del_z=NULL, *dwell_time=NULL, *dwell_counts=NULL;
    int del_trim, crys_shft, crys_pwr2, axial_shft, axial_pwr2;
    int span2, ax, ay, bx, by, headA, prompt;
    int r_theta, calc_proj, calc_theta, calc_ring_diff, calc_axis, calc_plane_offset;
    int tot_crys, study_inter_cnt, itmpA, itmpB;
    int skip_hist, local_events[2];
    
    int num_sinos, tot_sinos, sino_ptr, tot_sino_size;
    int crys_pwr2_sq, axial_pwr2_sq, delay_offset, eff_tot, dwell_tot;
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
    
    float src_ratio, rtmp, avg;
    float *fsino=NULL, *ftmp_ptr=NULL, *singles=NULL, *raw_singles=NULL;
    float *attn=NULL, *blank=NULL;
    float *crys_avg=NULL, *crys_inter=NULL;
    float *avg_theta_cnt=NULL, *avg_Z_cnt=NULL, *avg_seg_cnt=NULL;
    float *axial_prompt=NULL, *axial_delay=NULL, *axial_delay_prompt=NULL;
    float *dwell_corr=NULL;
    
    double del_t;
    time_t t0, t1, t2;
    
    int64_t next_coins;

    //event_word32 ew;
    static pEvent_Word64   ew_64;
    
    pList_Mode plist_mode = NULL;
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    
    char ErrBuf[STRLEN], str0[STRLEN];
    
    FILE *fptr;
    

    /* Check for using dwell time calculation */
    if (!_use_dwell_time) return(SUCCESS);
    /* Get "start" time */
    time(&t0);
    
    /* Clear error flag */
    Errflg = SUCCESS;
    _dwell_pass = TRUE;                 /* Set dwell pass flag */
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
    /* Get pointer to dwell time histogram */
    dwell_time = phist_data->dwell_time;
    dwell_counts = phist_data->dwell_counts;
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
    
    // DFN 08/20/04  Added arrays for correction of dwell/counts
    dwell_corr = (float *) malloc((unsigned int) tot_crys * sizeof(float));
    if (dwell_corr == NULL) {
      sprintf(ErrBuf, " Memory allocation error for dwell and counts correction: %ul bytes.", 
              ((unsigned int) tot_crys * sizeof(float)));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      _dwell_pass = FALSE;              /* Clear dwell pass flag */
      return(FAILURE);     
    }
    
    /* Clear dwell time histogram arrays */
    izero(dwell_time, tot_crys);
    izero(dwell_counts, tot_crys);
    
    /* Now start histogramming */
    /* Get pointer to starting sino and off window (if present) */
    cur_sino = sino;
    cur_off_wind = off_wind;
    
    _tot_coins = 0;
    next_coins = 1000000L;
    eff_tot = 0;            /* Clear "bad" counts */
    sprintf(ErrBuf, "Starting dwell time histogramming.");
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
            if (Errflg) {         /* Already freed? */
              /* Check for allocated arrays */
              if (dwell_corr != NULL) free((void *) dwell_corr);
              _dwell_pass = FALSE;              /* Clear dwell pass flag */
               return(FAILURE);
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
            /* Output the histogram */
            //if (_debug & DEBUG_DWELL_TIME) {
                if (_local) {
                      strcpy(str0, "debug_dwell_time.eff");
                } else {
                      strcpy(str0, _base_output_filename);
                      strcat(str0, "_dwell_time.eff");
                }
                /* Open the file by just doing a write with "ab+" */
                fptr = fopen(str0, "ab+");     /* Open the file */
                if (fptr == NULL) {                   /* A "real" problem now */
                  sprintf(ErrBuf, "Error opening debug dwell time file - %s.", str0);
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                  /* Check for allocated arrays */
                  if (dwell_corr != NULL) free((void *) dwell_corr);
                  _dwell_pass = FALSE;              /* Clear dwell pass flag */
                  return(FAILURE);
                }
                sprintf(ErrBuf, "Writing dwell time histogram.");
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stdout, "%s\n", ErrBuf);   
                for (i = 0; i < _axial_crys; i++) {
                  /* Output each ring */
                  fwrite(&dwell_time[i * _crys_per_ring], sizeof(int), 
                         _crys_per_ring, fptr);
                  /* Clear efficiencies */
                  izero((int *) &dwell_time[i * _crys_per_ring], _crys_per_ring);
                }
                sprintf(ErrBuf, "Writing dwell counts histogram.");
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stdout, "%s\n", ErrBuf);   
                for (i = 0; i < _axial_crys; i++) {
                  /* Output each ring */
                  fwrite(&dwell_counts[i * _crys_per_ring], sizeof(int), 
                         _crys_per_ring, fptr);
                  /* Clear efficiencies */
                  izero((int *) &dwell_counts[i * _crys_per_ring], _crys_per_ring);
                }
                fclose(fptr);
            //}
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
          if (Errflg) {
            /* Check for allocated arrays */
            if (dwell_corr != NULL) free((void *) dwell_corr);
            _dwell_pass = FALSE;              /* Clear dwell pass flag */
             return(FAILURE);
          }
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
        /* Check for "hist_on" */
        if (_hist_on && _tx_hist_on && 
            (_debug & DEBUG_DWELL_TIME) && !(_debug_ptr && (_debug & DEBUG_SINGLES_PROB))) {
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
              // DFN 07/11/03 Added support for "axial" offset correction
              if ((_src_type == TX_PtSrc) || (_src_type == Unknown_TXSrcType)) {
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
          
          // DFN 08/19/04 Added test for "same" plane when in coincidence mode
          //if ((ay != by) && (_acq_mode != ACQ_SINGLES)) skip_hist = SKIP_HIST;
        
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
            
              /* Get axial offset */
              Errflg = Calc_Axis_Plane_Offset(calc_ring_diff, _span, &calc_axis, &calc_plane_offset);
              if ((ay - by) == calc_ring_diff) {
                itmp = (ay << axial_shft) + by;
              } else {
                itmp = (by << axial_shft) + ay;
              }
              sino_ptr = sino_offset[itmp];         /* Get axial offset */
              if (sino_ptr != -1) {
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
                  if (prompt) {
                    dwell_counts[(_tx_ay *_crys_per_ring) + _tx_ax]++;
                  } else {        /* The "rest" are delays */
                    dwell_counts[(_tx_ay *_crys_per_ring) + _tx_ax]--;
                  }
                    
                  /* Check for debug output */
                 //if (_debug_ptr && (_debug & DEBUG_SINGLES_PROB) && 
                 //    (_tx_ax == 207) && (_tx_ay == 0)) {
                 //  /* Output time mark */
                 //  fprintf(_debug_ptr, "Time: %d\n",plist_mode->time_mark);
                 //  /* Check which packet we're working with */
                 //  if (_packet_type == PACKET_64) {
                 //    fprintf(_debug_ptr, "     Current packet: (lsb packet): %x %x %x %x \n", 
                 //                    (int) ew_64->msb0, (int) ew_64->byte0_2, 
                 //                    (int) ew_64->byte0_1, (int) ew_64->byte0_0);
                 //    fprintf(_debug_ptr, "                     (msb packet): %x %x %x %x \n", 
                 //                  (int) ew_64->msb1, (int) ew_64->byte1_2, 
                 //                  (int) ew_64->byte1_1, (int) ew_64->byte1_0);
                 //  } else {
                 //    /*
                 //    fprintf(stderr, "     Current packet: %x %x %x %x %x %x \n",
                 //                    (int) ew_48->msb, (int) ew_48->byte_4, 
                 //                    (int) ew_48->byte_3, (int) ew_48->byte_2, 
                 //                    (int) ew_48->byte_1, (int) ew_48->byte_0);
                 //    */
                 //    fprintf(_debug_ptr, "     Created 64-bit packet from 48-bit packet: (lsb packet): %x %x %x %x \n", 
                 //                    (int) ew_64->msb0, (int) ew_64->byte0_2, 
                 //                    (int) ew_64->byte0_1, (int) ew_64->byte0_0);
                 //    fprintf(_debug_ptr, "                                               (msb packet): %x %x %x %x \n", 
                 //                  (int) ew_64->msb1, (int) ew_64->byte1_2, 
                 //                  (int) ew_64->byte1_1, (int) ew_64->byte1_0);
                 //  }
                 //}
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
              }
            }
          }
        } else {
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
        }
      }
      if (_debug_ptr && (_debug & DEBUG_TIME) && (_tot_coins > 2048000L)) break; 

    }
    /* Get time for histogramming */
    time(&t1);
    del_t = difftime(t1, t0);
    sprintf(ErrBuf, " Dwell time histogramming time: %f secs.", del_t);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    // DFN 08/16/04  Added support for "big" block smoothing
    if ((_nAxes == 1) && (_debug & DEBUG_BIG_BLOCK)) {
      /* Add "crystals" together for "big" block - transaxially */
      for (i = 0; i < _axial_crys; i++) {
        itmp = (i * _crys_per_ring);
        for (j = 0; j < _crys_per_ring; j += 2) {
          dwell_time[itmp + j] += dwell_time[itmp + (j + 1)];
          dwell_time[itmp + (j + 1)] = dwell_time[itmp + j];
          /* Do the same for the "counts" */
          if (_debug & DEBUG_DWELL_TIME) {
            dwell_counts[itmp + j] += dwell_counts[itmp + (j + 1)];
            dwell_counts[itmp + (j + 1)] = dwell_counts[itmp + j];
          }
        }
      }
      /* Add "crystals" together for "big" block - axially */
      for (i = 0; i < _axial_crys; i += 2) {
        itmp = (i * _crys_per_ring);
        for (j = 0; j < _crys_per_ring; j++) {
          dwell_time[itmp + j] += dwell_time[(itmp + _crys_per_ring) + j];
          dwell_time[(itmp + _crys_per_ring) + j] = dwell_time[itmp + j];
          /* Do the same for the "counts" */
          if (_debug & DEBUG_DWELL_TIME) {
            dwell_counts[itmp + j] += dwell_counts[(itmp + _crys_per_ring) + j];
            dwell_counts[(itmp + _crys_per_ring) + j] = dwell_counts[itmp + j];
          }
        }
      }
    }
         
    /* Check dwell time for < 0 and get total */
    dwell_tot = 0;
    for (i = 0; i < tot_crys; i++) {
      if (dwell_time[i] < 0) dwell_time[i] = 0;
      dwell_tot += (int) dwell_time[i];
    }
    if ((_nAxes == 1) && (_debug & DEBUG_BIG_BLOCK)) {
      sprintf(ErrBuf, " Total dwell time : %f secs.", (((float) dwell_tot / _time_ticks) / 4.0F));
    } else {
      sprintf(ErrBuf, " Total dwell time : %f secs.", (float) dwell_tot / _time_ticks);
    }
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    /* Output the histogram */
    if (_debug & DEBUG_DWELL_TIME) {
      if (_local) {
          strcpy(str0, "debug_dwell_time.eff");
      } else {
          strcpy(str0, _base_output_filename);
          strcat(str0, "_dwell_time.eff");
      }
      /* Open the file by just doing a write with "wb" */
      if (_debug & DEBUG_PTSRC_POS) {
        fptr = fopen(str0, "ab+");     /* Open the file */
      } else {
        fptr = fopen(str0, "wb");     /* Open the file */
      }
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening debug dwell time file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Check for allocated arrays */
        if (dwell_corr != NULL) free((void *) dwell_corr);
        _dwell_pass = FALSE;              /* Clear dwell pass flag */
        return(FAILURE);
      }
      sprintf(ErrBuf, "Writing dwell time histogram.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _axial_crys; i++) {
        /* Output each ring */
        fwrite(&dwell_time[i * _crys_per_ring], sizeof(int), 
               _crys_per_ring, fptr);
      }
      sprintf(ErrBuf, "Writing dwell counts histogram.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _axial_crys; i++) {
        /* Output each ring */
        fwrite(&dwell_counts[i * _crys_per_ring], sizeof(int), 
               _crys_per_ring, fptr);
      }
      fclose(fptr);
    
      /* Get time for writing "last" histogram */
      time(&t2);
      del_t = difftime(t2, t1);
      sprintf(ErrBuf, " Dwell time histogram writing time: %f secs.", del_t);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    }
    
    
    /* Find the average dwell time and "normalize" dwell counts */
    avg = (float) dwell_tot / (float) tot_crys;
    itmp = 0;
    for (i = 0; i < _axial_crys; i++) {
      for (j = 0; j < _crys_per_ring; j++) {
        if ((dwell_time[itmp] <= 0) || (avg <= 0.0)) {
          rtmp = 1.0F;
        } else {
          rtmp = ((float) dwell_time[itmp] / avg);
        }
        /* Normalize the "counts" for dwell time */
        if (_debug & DEBUG_DWELL_TIME) {
          dwell_corr[itmp] = (float) dwell_counts[itmp] / rtmp;
        }
        rtmp = (DWELL_FACTOR / rtmp);
        dwell_time[itmp] = (int) rtmp;
        itmp++;
      }
    }
    /* Save average dwell time */
    _avg_dwell_time = avg;
    
    ///* Smooth using a threshold, ONLY in axial direction */
    //ErrStr = threshold_convolve_2D(dwell_corr, dwell_corr, 
    //            _crys_per_ring, _axial_crys, 
    //            BoxCar, NoConvType, 1, -1, 20.0);
    //if (ErrStr != NULL) {
    //  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
    //  fprintf(stderr, "%s\n", ErrStr);
    //  /* Check for allocated arrays */
    //  if (dwell_corr != NULL) free((void *) dwell_corr);
    //  _dwell_pass = FALSE;              /* Clear dwell pass flag */
    //  return(FAILURE);
    //}
    ///* "Correct" dwell time based on smoothed correction */
    //itmp = 0;
    //for (i = 0; i < _axial_crys; i++) {
    //  for (j = 0; j < _crys_per_ring; j++) {
    //    if ((dwell_time[itmp] <= 0) || (avg <= 0.0)) {
    //      savg = 1.0F;
    //    } else {
    //      savg = ((float) dwell_time[itmp] / avg);
    //    }
    //    /* Normalize the "counts" for dwell time */
    //    rtmp = (float) dwell_counts[itmp] / savg;
    //    if (dwell_corr[itmp] > 0.0F) {
    //      rtmp = (rtmp / dwell_corr[itmp]);
    //   } else {
    //     rtmp = 1.0F;
    //   }
    //   /* Get "corrected" dwell time */
    //   savg *= (rtmp * DWELL_FACTOR);
    //   dwell_time[itmp] = (int) savg;
    //   rtmp = dwell_corr[itmp] * DWELL_FACTOR;
    //   dwell_counts[itmp] = (int) rtmp;
    //   itmp++;
    // }
    //}
    
    /* Output the "correction" dwell histogram */
    if (_debug & DEBUG_DWELL_TIME) {
      if (_local) {
          strcpy(str0, "debug_dwell_time.eff");
      } else {
          strcpy(str0, _base_output_filename);
          strcat(str0, "_dwell_time.eff");
      }
      /* Open the file by just doing a write with "ab+" */
      fptr = fopen(str0, "ab+");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening debug dwell time file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        /* Check for allocated arrays */
        if (dwell_corr != NULL) free((void *) dwell_corr);
        _dwell_pass = FALSE;              /* Clear dwell pass flag */
        return(FAILURE);
      }
      sprintf(ErrBuf, "Writing corrected dwell time histogram.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _axial_crys; i++) {
        /* Output each ring */
        fwrite(&dwell_time[i * _crys_per_ring], sizeof(int), 
               _crys_per_ring, fptr);
      }
      sprintf(ErrBuf, "Writing smoothed dwell counts histogram.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);   
      for (i = 0; i < _axial_crys; i++) {
        /* Output each ring */
        fwrite(&dwell_counts[i * _crys_per_ring], sizeof(int), 
               _crys_per_ring, fptr);
      }
      fclose(fptr);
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
    
    /* Check for allocated arrays */
    if (dwell_corr != NULL) free((void *) dwell_corr);
    _dwell_pass = FALSE;              /* Clear dwell pass flag */
    
    return(SUCCESS);
}
