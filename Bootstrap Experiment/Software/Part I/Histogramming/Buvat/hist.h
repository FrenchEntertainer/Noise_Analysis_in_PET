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
**   $Archive:   //CMSServer/PVCS/CCM/archives/Projects/Common/hist/hist.h-arc  $
**  $Workfile:   hist.h  $
**    $Author:   newport  $
**  $Revision:   1.1  $
**      $Date:   Apr 05 2005 14:26:36  $
**   $Modtime:   Apr 05 2005 10:54:34  $
**
*******************************************************************************/


/*

   hist.h
   
    This file contains the definitions for use by "hist.c" and 
   callable by other routines.
   
   NOTE: microPET is a registered trademark of Concorde Microsystems, Inc.


*/

#ifdef __cplusplus
extern  "C"  {
#endif

/* Define a "reference" for this header file */
#ifndef HIST_HEADER
#define HIST_HEADER

/* Define the current version number of the code. Now defined externally,
    but if not defined, define it as 0.0 */
#ifndef VERSION
#define VERSION         0.0F         /* Null version # of code & includes */
#endif

#if EXE_PROC == WINPC_EXE
#if !defined(AFX_STDAFX_H__92D52092_D3C4_48BF_A9CB_66A3E6F9A9CC__INCLUDED_)
#define AFX_STDAFX_H__92D52092_D3C4_48BF_A9CB_66A3E6F9A9CC__INCLUDED_

#if _MSC_VER > 1000
#pragma once
#endif // _MSC_VER > 1000

#define WIN32_LEAN_AND_MEAN		// Exclude rarely-used stuff from Windows headers

#include <stdio.h>
#include <windows.h>

// TODO: reference additional headers your program requires here

//{{AFX_INSERT_LOCATION}}
// Microsoft Visual C++ will insert additional declarations immediately before the previous line.

#endif
#endif

/* Include various header files for "support" */
#include <stddef.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <malloc.h>
#include <math.h>
#include <errno.h>
#include <time.h>
#include <sys/timeb.h>

/* Include support for general utilities and file utilities */
#include "file_utilities.h"
#include "diagnostic_PRF.h"

#define BUILD_CODE "microPET"       /* Build identifier */


/* microPET definitions */ 


#define MAX_EVENTS          10240               /* Maximum events per buffer */
#define MIN_BYTES           24                  /* Minimum bytes - common denominator */
#define MAX_PACKET_RETRIES  65536               /* Maximum packet ID retries */
/* Maximum buffer read based on events */
#define MAX_BUF_READ        (MIN_BYTES * MAX_EVENTS)

/* Maximum number of sync errors to allow before terminating */
#define MAX_SYNC_ERRORS     32

#define NUMHEADS    2               /* # of "heads" */

#define BLK_TRANS_CRYS      8       /* # of transaxial "crystals" per block */
#define BLK_AXIAL_CRYS      8       /* # of axial "crystals" per block */
#define INTRINSIC_OFFSET    4       /* Crystal offset to "top center" of ring */
#define DEPTH_OF_INTER      4.584F  /* Depth of interaction in mm */

/* Definitions for microPET "models" - rodent/primate/etc. - found in "MicroPet.h" */

/* Define some default parameters, use PRIMATE definitions */
#define NUM_TRANS_BUCKETS   6           /* # of "virtual" buckets */
#define NUM_AXIAL_BLKS      4           /* # of axial blocks */
#define NUM_TRANS_BLKS      42          /* Default transaxial blks */
#define DEF_PROJS           192         /* Default # of projections */
#define DEF_RADIUS          130.673F    /* Default detector radius */
#define DEF_RFOV            120.67F     /* Default radial field-of-view */
#define DEF_PTSRC_RADIUS    110.49F     /* Default pt src radius */
#define DEF_STEPS_PER_REV   4096        /* Default pt src encoder */
#define DEF_ACCEL           0.013653F   /* Default acceleration - steps/ms */
#define MIN_OPTICAL_ROT     128         /* Range around optical switch */
#define MAX_OPTICAL_ROT     3968        /* Range around optical switch */
#define MIN_OPTICAL_TIME    10          /* Minimum time between optical switches (msecs) */
/* Total # of blocks */
#define TOT_BLKS        (NUM_AXIAL_BLKS * NUM_TRANS_BLKS)
/* # of blocks per "head" */
#define NUMBLOCKS       (TOT_BLKS / NUMHEADS)

/*#define AXIAL_CRYS_PITCH        2.423F  /* Axial crystal pitch in mm */
/*#define TRANS_CRYS_PITCH        2.444F  /* Transaxial crystal pitch in mm */

#define AXIAL_CRYS_PITCH        2.423F  /* Axial crystal pitch in mm */
/* Transaxial crystal pitch in mm */
#define TRANS_CRYS_PITCH        2.444F

/* Define a default system deadtime value in secs */
#define DEF_DEADTIME            1.5E-6F
#define NUM_RATE_COUNTERS       4           /* Number of prompts/delays rate counters (i.e. samples for deadtime) */
#define RUNNING_DEADTIME        3           /* "Running" average deadtime calculation */

/* Bed position defines */
/* Conversion to cm from horizontal encoder steps */
#define CM_PER_HORIZ_ENCODER_STEPS  0.0006350F
/* Conversion to cm from vertical encoder steps */
#define CM_PER_VERT_ENCODER_STEPS   0.0001967F

#define DEF_MU          0.090F          /* Default "mu" per cm for water */

/* 1KHz clock is NOT "really" 1KHz. It is derived from the 256ns 
   coincidence clock. Therefore, define a "ticks/sec" to 
   determine the "real" time (make it a "float"). */
#define PRF_TICKS       1000.0F         /* Clock "ticks" per sec on PRF systems */
#define DEL_TIME_INTR   0.001F          /* "Time" between ticks */
#define CC_CPU_TICKS    953.6743F       /* CC CPU "ticks" per sec */
#define CC_CPU_TICKS_CORRECT 1.048576F  /* Correction of above based on 1000.0/sec */

/* To include tag events or not to include tag events */

#define INCLUDE_TAG     TRUE            /* Flag to include tags */
#define NO_TAG          FALSE           /* Flag to not include tags */

/* Define types of rebinning */
#define SSRB_in     0                   /* Single-slice rebinning */
#define FULL_3D_in  1                   /* 3D rebinning */
   /* "Real" definitions */
#define SSRB        SingleSliceRebin    /* Single-slice rebinning */
#define FULL_3D     Full3DBin           /* 3D rebinning */

/* Define types of acquisition mode */
#define ACQ_COIN_in         0               /* Emission coincidence acq. */
#define ACQ_SINGLES_in      1               /* TX singles acquisition */
#define ACQ_WINTXCOIN_in    2               /* Windowed TX coincidence acq. */
#define ACQ_TXCOIN_in       3               /* Non-windowed TX coin. acq. */
   /* "Real" definitions */
#define ACQ_COIN        Emission_Acq        /* Emission coincidence acq. */
#define ACQ_SINGLES     Singles_TX_Acq      /* TX singles acquisition */
#define ACQ_WINTXCOIN   Win_Coincidence_TX_Acq  /* Windowed TX coincidence acq. */
#define ACQ_TXCOIN      Coincidence_TX_Acq  /* Non_windwed TX coincidence acq. */

/* Define types of histogramming "state" */
#define SKIP_HIST       0                   /* Skip histogramming for current event */
#define DO_HIST         1                   /* "Normal" histogramming */
#define OFF_WINDOW_HIST 2                   /* "Off window" histogramming for TX scatter */

/* Define types of "dynamics" */
#define NO_DYNAMIC      0                   /* Not dynamic mode */
#define DYNAMIC_TIME    1                   /* Dynamic mode based on "time" */
#define DYNAMIC_COUNTS  2                   /* Dynamic mode based on "counts" */

/* Define directions for continuous horizontal bed motion (also used for plane step) */
#define HORIZ_CBM_OUT       -1              /* Horizontal bed moving "out" */
#define NO_HORIZ_CBM        0               /* No horizontal cont. bed motion or unknown */
#define HORIZ_CBM_IN        1               /* Horizontal bed moving "in" */
/* Define a maximum number of planes for continuous bed motion */
#define MAX_CBM_PLANES      8192            /* A "reasonable" number */

/* Define types of "delays" handling */
#define NO_DELAYS                   0           /* Delays are ignored */
#define SEPARATE_DELAYS             1           /* Delays incremented in separate sino */
#define SUBTRACT_DELAYS             2           /* Subtract delays from prompts */
#define SEPARATE_GENERATED_DELAYS   3           /* Generate a separate estimate for the delays */
#define SUBTRACT_GENERATED_DELAYS   4           /* Generate an estimate for the delays then subtract */

/* Define the "minimum" isotope half-life for decay correction */
#define MIN_HALF_LIFE       0.0025F     /* Min half-life */

/* Define a "maximum" attenuation correction value */
#define MAX_ATTN_CORR       30.0F       /* Max atten factor */
#define MIN_ATTN_INV        (1.0F / MAX_ATTN_CORR)   /* "Min" attn inverse */

/* Define values used during scatter correction of singles TX data for attenuation */
#define ATTN_MIN_SCAT           1.1F    /* Min plane atten factor for correcting scatter */
#define LOG_ATTN_SCAT_THRESHOLD 0.095F  /* log(attn) scatter calculation threshold - 1.0cm */

// DFN 03/01/05 Added support for "bow-tie" consistency of attn
#define DEF_BOW_TIE_ITERS       5       /* Default number of iterations */

/* Define point source parameters */
/* #define MM_PER_REV          1.0F         /* mm per revolution */
#define MM_PER_REV          0.5F        /* mm per revolution */
/* Define "correction" for point source motion versus actual axial extent */
#define DEL_TX              0.1F        /* Just a "point" of a crystal */
/* Steps ("ticks") per revolution */
#define STEPS_PER_REV       DEF_STEPS_PER_REV 
/* #define AXIAL_OFFSET        -12         /* Subtract # of revs BEFORE FOV */ 
#define AXIAL_OFFSET        0           /* Subtract # of revs BEFORE FOV */
/* "Range" of points around "pt source" in coincidence mode */
#define DEL_VALID_PTS       2
/* "Range" of points around "pt source" to avoid in singles mode */
#define INVALID_SINGLES     16
/* "Minimum" number of passes per correction during component-based normalization */
#define MIN_PASSES_PER_CORR 2               /* Default is "2" */
#define NUM_D_PR_SMOOTH     8               /* Default to smooth axial delay/prompt is "8" */

/* Define a default smooth for a singles attenuation correction */
#define DEF_SINGLES_ATTN_SMOOTH     0           /* Make it 2 smoothing iterations, if necessary */


/* Define a "maximum" point source axial value (also "<" 0) */
#define MAX_AXIAL_VAL   4000            /* Actually a "-1" is 4095 */

/* Define a time delay for the reading of the pt src encoder */
//#define PT_SRC_DELAY    11.0F            /* In msec */
#define PT_SRC_DELAY    0.0F            /* In crystals */

/* Define output mode types */
#define OUT_NONE_in    -1               /* No output set */
#define OUT_SINO_in    0                /* Sinogram output */
#define OUT_ATTN_in    1                /* Attn output */
#define OUT_NORM_in    2                /* Norm output */
   /* "Real" definitions */
#define OUT_NONE    UnknownData         /* No output set */
#define OUT_SINO    SinoData            /* Sinogram output */
#define OUT_NORM    NormData            /* Norm output */
#define OUT_ATTN    AttnData            /* Attn output */

/* Define point source normalization "types" */
#define COMP_NORM   0                   /* "Component"-based normalization */
#define PLANE_NORM  1                   /* "Plane"-based, i.e. "inverse" */

/* Define a "minimum" norm value before inversion */
#ifndef MIN_NORM
#define MIN_NORM    0.001F              /* "MAX" norm of 1000.0 */
#endif

/* Define a default smoothing threshold */
#define DEF_THRESHOLD       20.0F       /* 20% lower/upper threshold */

/* Define debug "types" */
#define NODEBUG                 0x00000000          /* No debug specified */
#define DEBUG_TIME              0x00000001          /* Debug time marks */
#define DEBUG_PTSRC_CORR        0x00000002          /* Debug pt src correction array */
#define DEBUG_PTSRC_HIST        0x00000004          /* Debug pt src position with hist */
#define DEBUG_PTSRC_POS         0x00000008          /* Debug pt src position with hist */
#define DEBUG_INPUT_PTSRC_CORR  0x00000010          /* Debug test pt src correction array */
#define DEBUG_SYNC_ERROR        0x00000020          /* Debug sync errors */
#define DEBUG_SINGLES           0x00000040          /* Debug block singles */
#define DEBUG_BLOCK_MASK        0x00000080          /* Debug block mask in attn calculation */
#define DEBUG_PTSRC_BIN         0x00000100          /* Debug pt src position into binary files */
#define DEBUG_COMP_NORM         0x00000200          /* Debug component norm into binary files */
#define DEBUG_IN_EFF            0x00000400          /* Debug efficiency with input file */
#define DEBUG_PTSRC_CALIB       0x00000800          /* Debug pt src position into files */
#define DEBUG_ROTATING_CORR     0x00001000          /* Debug pt src position into files */
#define DEBUG_COMP_NORM_TXT     0x00002000          /* Debug component norm into text data files */
#define DEBUG_INPUT_COMP_NORM   0x00004000          /* Generate norm from debug component norm */
#define DEBUG_USE_DEF_GEO       0x00008000          /* Use default geometric corrections */
#define DEBUG_PRE_NORM          0x00010000          /* Norm "sino" pre-normed */
#define DEBUG_FULL_CRYS_EFF     0x00020000          /* Output FULL crystal efficiency - no corrections */
#define DEBUG_DIRECT_EFF        0x00040000          /* Generate efficiencies ONLY from directs during emission */
#define DEBUG_GEN_RANDOMS       0x00080000          /* Debug generation of delays */
#define DEBUG_DWELL_TIME        0x00100000          /* Debug dwell time */
#define DEBUG_BIG_BLOCK         0x00200000          /* Debug "big" block smoothing for singles */
#define DEBUG_OUTPUT_BIG_BLOCK  0x00400000          /* Debug "big" block smoothing for singles */
#define DEBUG_ATTN_BIG_BLOCK    0x00800000          /* Debug "big" block smoothing for singles */
#define DEBUG_SINGLES_PROB      0x01000000          /* Debug singles problem */
#define DEBUG_CC_COUNTERS       0x02000000          /* Debug CC counters */

/* Define an "output" rate for certain diagnostic messages */
#define NEXT_SRC_COUNT      20                      /* Rotating source messages */

/* Define a maximum temporary array size */
#define MAXTEMP             8192

/* Define some "maximum" values for "default" arrays */
#define MAXPROJS                1024            /* Max projections */
#define MAXZELEMS               1024            /* Max Z elements */
#define DWELL_FACTOR            10000.0F        /* Dwell time scale factor for histogramming */
#define EFF_OUTPUT_FACTOR       10000.0F        /* Efficiency scale factor for integer output */
#define SINGLES_PROB_TIME       0               /* Time mark to start output at */
#define RANDOMS_FACTOR          10000.0F        /* Randoms estimation scale factor */
#define SCALE_RANDOMS_FACTOR    1000.0F         /* Scale factor for the prompts/randoms estimation due to "fractions" */

/* Define a maximum number of arguments on a line */
#define MAX_CMD_ARGS        128


/* Now for Command File parameters */
enum Command_Parms {
    Model_Cmd, 
    Hist_Type_Cmd, 
    NProjs_Cmd,  
    Span_Cmd, 
    Ring_Diff_Cmd, 
    Acq_Mode_Cmd, 
    Delays_Cmd, 
    Output_Mode_Cmd, 
    Dynamic_Mode_Cmd, 
    Dynamic_Counts_Cmd, 
    Gates_Cmd, 
    Gates_Range_Cmd, 
    Gates_Descr_Cmd, 
    Isotope_Cmd, 
    Half_Life_Cmd, 
    Deadtime_Cmd, 
    Blank_File_Cmd, 
    Blank_Offset_Cmd, 
    Smooth_Type_Cmd, 
    Smooth_Iters_Cmd, 
    Smooth_Threshold_Cmd, 
    TX_Scatter_Correct_Cmd, 
    Scatter_Angle_Cmd, 
    Percent_Scatter_Cmd, 
    List_File_Cmd, 
    List_Offset_Cmd, 
    Scan_File_Cmd, 
    Scan_Order_Cmd, 
    Scan_Data_Type_Cmd, 
    Scan_Endian_Cmd, 
    Scan_Offset_Cmd, 
    Remap_Sino_Cmd, 
    Eff_File_Cmd, 
    Crys_Inter_Cmd, 
    Geom_File_Cmd, 
    Plane_Profile_Cmd, 
    Log_File_Cmd, 
    TX_Pos_Cmd, 
    Pt_Src_Rad_Cmd,
    Cyl_Rad_Cmd, 
    Norm_Type_Cmd, 
    Out_Bound_Norm_Cmd,
    Verbose_Cmd, 
    Time_Window_Cmd, 
    Use_Measured_Cmd, 
    Use_Encoder_Cmd, 
    Pt_Src_Cal_Cmd, 
    Pt_Src_Corr_Cmd, 
    TX_Src_Type_Cmd, 
    CBM_Geo_Norm_Cmd, 
    Debug_Cmd, 
    Fan_Beam_Cmd, 
    Hist_Start_Cmd, 
    Hist_Stop_Cmd, 
    Local_Drive_Cmd, 
    Append_Sino_Cmd, 
    Non_511keV_Cmd, 
    Fixed_Pt_Src_Cmd, 
    Attn_Consist_Cmd, 
    NumCommand_Parms
};

/* Define global structures */

/* Histogram data structure */
typedef struct HIST_DATA {
    /* Pointers for Z elements information */
    int *z_elems;               /* Number of Z elements per segment (just points to one in "study") */
    int *del_z;                 /* Total of Z elements UP TO segment */
    /* Pointers for crystal and block histograms - normalization stuff
       in particular, the component-based normalization */
    int *crys_hist;            /* Crystal histogram array */
    int *blk_hist;             /* Block histogram array */
    int *blk_avg;              /* "Average" of block histogram array */
    float *crys_inter;          /* Crystal interference array */
    float *crys_avg;            /* "Average" of crystal interference */
    int *bucket_hist;          /* Bucket histograms for TX verify */
    int *geom_profile;         /* Geometric profile */
    /* Pointers for the "mean" counts for normalization */
    float *avg_theta_cnt;       /* "Average" counts in each theta */
    float *avg_Z_cnt;           /* "Average" counts in each plane */
    float *avg_seg_cnt;         /* "Average" counts in each segment */
    /* Pointer for the "dwell time" for rotating src acquisitions */
    int *dwell_time;            /* "Dwell time" histogram - similar to efficiency */
    int *dwell_counts;          /* "Dwell counts" histogram - similar to efficiency */
    /* Offset arrays into the sinograms for a LOR pair based on the 
       "selected" span and ring difference */
    int *r_offset;              /* Radial offset */
    int *theta_offset;          /* Angular offset */
    int *rt_offset;             /* "Both" radial and angular offset */
    int *sino_offset;           /* Sinogram offset */
    /* Pointers for singles rates and number of samples */
    int *ptsrc_corr;            /* Point source correction array */
    int *singles_samples;       /* Number of singles samples */
    float *singles;             /* Total singles per block */
    float *current_singles;     /* "Last" singles sample per block */
    int *raw_singles_samples;   /* Number of "raw" singles samples */
    float *raw_singles;         /* Total "raw" singles per block */
    float *current_raw_singles; /* "Last" "raw" singles sample per block */
    int deadtime_samples;       /* Number of deadtime samples */
    float current_deadtime;     /* "Last" deadtime calculation */
    float deadtime;             /* Current deadtime total from samples */
    int *deadtime_delays;       /* Delays sinogram for deadtime */
    /* Pointer for continuous bed motion information */
    int *cbm_plane_start;       /* Start times for cont. bed motion planes */
    int *cbm_plane_offset;      /* Current plane offset in sinograms for cont. bed motion */
    int *cbm_plane_LORs;        /* Number of LORs per plane */
    int *cbm_total_LORs;        /* Current total of LORs for each sampled plane */
    int *cbm_step_count;        /* Total number of steps for each sampled plane */
    int *cbm_output_planes;     /* Planes that have been written to disk during CBM */
    float *cbm_in_sino;         /* Input sinogram for cont. bed motion */
    float *cbm_out_sino;        /* Output sinogram for cont. bed motion */
    /* Pointers for actual histogramming arrays */
    int *sino;                  /* Integer histogram (sinograms) */
    int *off_wind;              /* Integer "off window" sinogram for TX scatter */
    float *fsino;               /* Float sinograms */
    float *blank;               /* Float blank sinogram */
    float *attn;                /* Float attenuation correction */
    float *scatter_profile;     /* Float TX scatter profile */
    float *scatter;             /* Float scatter sinogram */
    /* Define the arrays used during correction of delay/prompt ratios */
    float *axial_prompt;                /* Axial prompt histogram */
    float *axial_delay;                 /* Axial delay histogram */
    float *axial_delay_prompt;          /* Axial delay/prompt ratio */
    /* Define the arrays for temperatures */
    int   *temperature_samples;         /* Number of temperature samples per sensor */
    float *temperatures;                /* Temperature averages */
    /* Define the arrays for TX block singles processing */
    int   *tx_singles_samples;          /* Number of TX singles samples */
    float *tx_singles;                  /* TX singles samples */
    
} Hist_Data, *pHist_Data;

/* Component normalization data structure */
typedef struct COMP_NORM_DATA {
    /* Define the arrays used during generation of the component normalization */
    int   *axial_avg;                   /* Axial ring histogram */
    float *faxial_avg;                  /* Normalized axial ring histogram */
    float *axial_prompt;                /* Axial prompt histogram */
    float *axial_delay;                 /* Axial delay histogram */
    float *axial_delay_prompt;          /* Axial delay/prompt ratio */
    int   *axial_geo_prompt;            /* Axial geometric prompt histogram */
    int   *axial_geo_delay;             /* Axial geometric delay histogram */
    float *axial_geo_delay_prompt;      /* Axial geometric delay/prompt ratio */
    float *angle_avg;                   /* Normalized transaxial angle average */
    float *crys_inter_prompt;           /* Transaxial prompt histogram */
    float *crys_inter_delay;            /* Transaxial delay histogram */
    float *crys_inter_delay_prompt;     /* Transaxial delay/prompt ratio */
    float *fcrys_hist;                  /* "float" crystal efficiency histogram */
    float *axial_crys_hist;             /* "float" axial crystal efficiency histogram */
    float *transaxial_crys_hist;        /* "float" transaxial crystal efficiency histogram */
    float *blk_crys_hist;               /* "float" block crystal efficiency histogram */
    float *axial_blk_crys_hist;         /* "float" axial block crystal efficiency histogram */
    float *transaxial_blk_crys_hist;    /* "float" transaxial block crystal efficiency histogram */
    float *avg_sino;                    /* "Average" sinogram */
    
} Comp_Norm_Data, *pComp_Norm_Data;

/* Define the globals used within the histogramming routines */

/* Prototyped functions */
int init_hist_data(pHist_Data);
void free_hist_data(pHist_Data);
int create_hist_data(pHist_Data);
int create_CMS_deadtime(pHist_Data);

void clear_TX();
void clear_horizontal_bed();
void clear_vertical_bed();
char *Get_Data_Directory(char *);
void get_dynamic_incs(pItems_Info);
int get_gating_bins(pItems_Info);
int get_min_max_horiz_pos(pData_Info, float *, float *);
int get_src_scan_count(pData_Info, int *, int *);
int get_event(pData_Info, pHist_Data);
int generate_estimated_randoms(pHist_Data);
int get_dwell_time(pHist_Data);

int output_sinogram(pHist_Data, pData_Info);
int output_cbm_sinograms(pHist_Data, pData_Info);
void remap_sinogram(char *, int);
int remap_frame(pHist_Data, pData_Info);
/*Aurelien - Modified signature */
int list_hist(pHist_Data, int*, int, int);

int Iterate_Attn_Consistency(float *, float *);
int scatter_correct_TX(float *, float *, float *, float *);
int generate_attn(float *, float *, float *, float *);
int smooth_crystal(float *);
int smooth_attn(pHist_Data);
int single_output_attn(pHist_Data, pData_Info);
int single_sino_attn(pHist_Data, pData_Info);
int output_attn(pHist_Data, pData_Info);
int sino_attn(pHist_Data, pData_Info);
int output_comp_blank(pHist_Data, pData_Info);

int init_comp_norm_data(pComp_Norm_Data);
void free_comp_norm_data(pComp_Norm_Data);
int create_comp_norm_data(pComp_Norm_Data);
int output_norm(pHist_Data, pData_Info);
int output_norm_inv(pHist_Data, pData_Info);
int output_comp_norm(pHist_Data, pData_Info);
int output_cyl_comp_norm(pHist_Data, pData_Info);

#ifdef HIST_ROUTINES

/* Define the "commands" found in the command file */
static Parm_Info _cmds_info[] = {
    Model_Cmd,              "model", 
    Hist_Type_Cmd,          "histogram_type", 
    NProjs_Cmd,             "num_projs",  
    Span_Cmd,               "span", 
    Ring_Diff_Cmd,          "ring_diff", 
    Acq_Mode_Cmd,           "acq_mode", 
    Delays_Cmd,             "delays", 
    Output_Mode_Cmd,        "output_mode", 
    Dynamic_Mode_Cmd,       "dynamic", 
    Dynamic_Counts_Cmd,     "dynamic_trues", 
    Gates_Cmd,              "gating_bins", 
    Gates_Range_Cmd,        "gating_range", 
    Gates_Descr_Cmd,        "gating_description", 
    Isotope_Cmd,            "isotope", 
    Half_Life_Cmd,          "half_life", 
    Deadtime_Cmd,           "deadtime_correction",
    Blank_File_Cmd,         "blank_filename", 
    Blank_Offset_Cmd,       "blank_offset", 
    Smooth_Type_Cmd,        "smooth_type", 
    Smooth_Iters_Cmd,       "smooth_iters", 
    Smooth_Threshold_Cmd,   "smooth_threshold", 
    TX_Scatter_Correct_Cmd, "tx_scatter_correction",  
    Scatter_Angle_Cmd,      "scatter_angle", 
    Percent_Scatter_Cmd,    "percent_scatter", 
    List_File_Cmd,          "listmode_filename", 
    List_Offset_Cmd,        "listmode_offset",  
    Scan_File_Cmd,          "output_filename", 
    Scan_Order_Cmd,         "output_order", 
    Scan_Data_Type_Cmd,     "output_data_type", 
    Scan_Endian_Cmd,        "output_endian", 
    Scan_Offset_Cmd,        "output_offset", 
    Remap_Sino_Cmd,         "remap_filename", 
    Eff_File_Cmd,           "eff_filename", 
    Crys_Inter_Cmd,         "crys_inter_filename", 
    Geom_File_Cmd,          "geometric_filename", 
    Log_File_Cmd,           "log_filename", 
    Plane_Profile_Cmd,      "plane_profile_filename", 
    TX_Pos_Cmd,             "txsrc_pos_filename",
    Pt_Src_Rad_Cmd,         "ptsrc_radius",
    Cyl_Rad_Cmd,            "cyl_radius", 
    Norm_Type_Cmd,          "norm_type", 
    Out_Bound_Norm_Cmd,     "out_of_bounds_norm", 
    Verbose_Cmd,            "verbose", 
    Time_Window_Cmd,        "timing_window", 
    Use_Measured_Cmd,       "use_measured_position", 
    Use_Encoder_Cmd,        "use_encoder", 
    Pt_Src_Cal_Cmd,         "calibrate_pt_src", 
    Pt_Src_Corr_Cmd,        "pt_src_correction", 
    TX_Src_Type_Cmd,        "tx_src_type", 
    CBM_Geo_Norm_Cmd,       "cbm_geometric_norm", 
    Debug_Cmd,              "debug", 
    Fan_Beam_Cmd,           "fan_beam", 
    Hist_Start_Cmd,         "histogram_start", 
    Hist_Stop_Cmd,          "histogram_stop", 
    Local_Drive_Cmd,        "local_drive", 
    Append_Sino_Cmd,        "append_sino", 
    Non_511keV_Cmd,         "non_511kev_scaling", 
    Fixed_Pt_Src_Cmd,       "fixed_pt_src", 
    Attn_Consist_Cmd,       "attn_consistency", 
    END_OF_PARMS,           0
};

/* Define a pointer to a model and study structure */
pModel_Info         _pModel = NULL;             /* No model defined */
pPET_Study_Info     _pStudy = NULL;             /* No study defined */
pBlock_Numbering    _pBlock_Numbers = NULL;     /* Block numbering */

/* Define global variables */
int _packet_type = PACKET_8;                    /* Default is "bytes" - i.e. UNKNOWN */
int _packet_size = PACKET_SIZE_8;               /*    namely, 1-byte */
int _packet_size_x2 = PACKET_SIZE_16;           /*    namely, 2-bytes */
int _packet_size_x3 = 3 * PACKET_SIZE_8;        /*    namely, 3-bytes */
int _packet_size_x4 = PACKET_SIZE_32;           /*    namely, 4-bytes */
int _packet_size_x5 = 5 * PACKET_SIZE_8;        /*    namely, 5-bytes */
int _packet_size_x6 = 6 * PACKET_SIZE_8;        /*    namely, 6-bytes */

int _model = PRIMATE;                           /* Default is "PRIMATE" */

int _verbose = FALSE;                           /*  No "Verbose" output */ 
int _local = FALSE;                             /* Not a "local" drive (for the TX src pos info) */
int64_t _sync_error_counter = 0L;               /* "sync" error counter */
int64_t _event_counter = 0L;                    /* Event counter */
int64_t _rcved_prompts = 0L;                    /* Received prompt counter */
int64_t _rcved_delays = 0L;                     /* Received delay counter */    
int64_t _prompt_counter = 0L;                   /* Prompt counter */
int64_t _delay_counter = 0L;                    /* Delay counter */
int64_t _true_counter = 0L;                     /* True counter */   
int64_t _unhist_prompt_counter = 0L;            /* Unhistogrammed prompt counter */   
int64_t _unhist_delay_counter = 0L;             /* Unhistogrammed delay counter */   
int64_t _unhist_true_counter = 0L;              /* Unhistogrammed true counter */
int64_t _scatter_counter = 0L;                  /* Scatter prompt counter */
int64_t _scatter_delay_counter = 0L;            /* Scatter delays counter */
int64_t _time_counter = 0L;                     /* Time counter */
int64_t _tevent_counter = 0L;                   /* Total events counter */
int64_t _tbyte_counter = 0L;                    /* Total bytes used counter */
int64_t _singles_counter = 0L;                  /* Total singles acquired */
int64_t _ptsrc_singles_counter = 0L;            /* Total "ptsrc" singles acquired */
int64_t _event_singles_counter = 0L;            /* Total "coincidence" singles acquired */
int64_t _invalid_crystal_counter = 0L;          /* Invalid crystal event counter */
int64_t _unk_tag_counter = 0L;                  /* Unknown tag counter */
int64_t _unk_event_counter = 0L;                /* Unknown event counter */
int64_t _skip_counter = 0L;                     /* "Skipped" event counter */
int64_t _unused_counter = 0L;                   /* "Unused" event counter */
int64_t _sync_bytes_lost = 0L;                  /* Lost bytes due to sync errors */

/* DFN 05/12/03 Prompt/delay rates */
int     _counter_channel = -1;                  /* Counter channel */
int     _rcved_count = 0L;                      /* Received count */
int     _prompt_rate = 0L;                      /* Prompt rate - averaged over frame */
int     _delay_rate = 0L;                       /* Delay rate - averaged over frame */
int64_t _prompt_counts_total = 0L;              /* "Total" of received prompt counts */
int64_t _delay_counts_total = 0L;               /* "Total" of received delay counts */
int     _prompt_rcv_count = 0L;                 /* Count of received prompt counts */
int     _delay_rcv_count = 0L;                  /* Count of received delay counts */

/* DFN 11/12/04 Added independent prompt/delay channel rates */
int64_t _channel_prompt_counts_total[NUM_RATE_COUNTERS];    /* Prompt rate total by channel */
int64_t _channel_delay_counts_total[NUM_RATE_COUNTERS];     /* Delay rate total by channel */

/* Define the histogram data structure and the listmode buffer */
Hist_Data   _hist_data;
//event_word64 *_listbuf = NULL;

int64_t _tot_coins = 0;                 /* Histogrammed events */

/* DFN 04/23/03 Added a listbuf reset variable - i.e. gating */
int _listbuf_reset = FALSE;             /* Got to set it to go */

/* Define the X/Y crystal positions for the LOR and current event */
int _ax_head = 0;                       /* Head for crystal A */
int _ax_crys = 0;                       /* X position for crystal A */
int _ay_crys = 0;                       /* Y position for crystal A */
int _bx_head = 0;                       /* Head for crystal B */
int _bx_crys = 0;                       /* X position for crystal B */
int _by_crys = 0;                       /* Y position for crystal B */
int _current_event = 0;                 /* Current event type - prompt/delay */
int _double_singles = FALSE;            /* Identify a double single */

int _tot_blks = TOT_BLKS;               /* Total number of blocks */
int _numheads = NUMHEADS;               /* Variable for # of "heads" */
int _numblocks = NUMBLOCKS;             /*   # of blocks per head */
int _num_trans_modules = NUM_TRANS_BUCKETS;     /* Number of transaxial modules ("buckets") */

int _num_axial_blks = NUM_AXIAL_BLKS;   /* Variable for # axial blocks */
int _num_trans_blks = NUM_TRANS_BLKS;   /*   # transaxial blocks */

int _axial_crys_per_blk = BLK_AXIAL_CRYS;       /* # of axial crystals per block */
int _trans_crys_per_blk = BLK_TRANS_CRYS;       /* # of transaxial crystals per block */
/* # of crystals per ring and module */
int _crys_per_ring = NUM_TRANS_BLKS * BLK_TRANS_CRYS;
int _crys_per_module = NUM_TRANS_BLKS * BLK_TRANS_CRYS / NUM_TRANS_BUCKETS;
/* # of axial crystals */ 
int _axial_crys = NUM_AXIAL_BLKS * BLK_AXIAL_CRYS;

/* X crystal offset for rotation and/or partial acquistion */
int _x_crys_offset = 0;                 /* Default is obviously "0" */
/* Define min/max X/Y crystal values */
int _min_x_crys = MAX_POS_INT32;        /* Min X crystal */
int _max_x_crys = MAX_NEG_INT32;        /* Max X crystal */
int _min_y_crys = MAX_POS_INT32;        /* Min Y crystal */
int _max_y_crys = MAX_NEG_INT32;        /* Max Y crystal */

/* Flag identifying limited memory */
int _limited_memory = FALSE;            /* Obviously, the default is FALSE */

int _def_projs = DEF_PROJS;         /* Default # of projection elements for given model */
int _study_projs = DEF_PROJS;       /* Default # of projection elements for current study */
/* Default # of transaxial angles */
int _def_angles = (NUM_TRANS_BLKS * BLK_TRANS_CRYS) / 2;

/* Number of axes */
int _nAxes = 1;                     /* Initially just 1, segment 0 */
int _max_Z = 0;                     /* "Maximum" sinogram planes in segment 0 */
int _tot_Z = 0;                     /* Total number of sinogram planes, initially 0 */

/* Default intrinsic crystal offset */
int _intrinsic_crystal_offset = INTRINSIC_OFFSET;

/* Variables and pointers for remapping of sinograms based on mapping file */
int _remap = FALSE;                 /* Remapping flag */
int _remap_projs = 0;               /* # of projections in remapping */
int _remap_angles = 0;              /* # of transaxial angles in remapping */
int _remap_sino_size = 0;           /* Remapped sinogram size */
int _remap_sino_in = FALSE;         /* Input sinogram to be remapped */
int *_remap_sino = NULL;            /* Pointer to remapped sinogram */
int *_proj_map = NULL;              /* Pointer to map for projections */
int *_angle_map = NULL;             /* Pointer to map for angles */

float _remap_crystal_pitch = 0.0F;  /* Remapped "crystal" pitch in cm */
float *_remap_fsino = NULL;         /* Pointer to remapped float sinogram */
float *_proj_frac0 = NULL;          /* Pointer to fraction 0 for projections */
float *_proj_frac1 = NULL;          /* Pointer to fraction 1 for projections */
float *_angle_frac0 = NULL;         /* Pointer to fraction 0 for angles */
float *_angle_frac1 = NULL;         /* Pointer to fraction 1 for angles */

/* # of "valid" points around the pt src location in "windowed" mode */
int _del_valid_pts = DEL_VALID_PTS;

float _axial_pitch = AXIAL_CRYS_PITCH;  /* Default axial crystal pitch in mm */
float _trans_pitch = TRANS_CRYS_PITCH;  /*   transaxial crystal pitch in mm */
float _axial_plane_size = AXIAL_CRYS_PITCH / 20.0F;  /* Default axial plane pitch in cm */
float _depth_of_inter = DEPTH_OF_INTER; /*   depth of interaction */
float _radius = (DEF_RADIUS + DEPTH_OF_INTER);  /* Detector radius w/ doi */
float _rFov = DEF_RFOV;                 /* Default radial field-of-view */
float _ptsrc_radius = DEF_PTSRC_RADIUS;     /* Point source radius */
float _mm_per_rev = MM_PER_REV;             /* Pt src mm per revolution default */
int _steps_per_rev = DEF_STEPS_PER_REV;     /* Pt src encoder steps per rev */
int _src_type = TX_PtSrc;                   /* Source type - point, line, maybe even RING!!! */
int _ptsrc_ax = 0;                          /* Current pt src position - adjusted for intrinsic */
int _ptsrc_ax_offset = 0;                   /*   Offset for "ptsrc_ax" into ptsrc corr array */
int _tx_scatter_file = FALSE;               /* No output transmission scatter sinogram */
int _tx_scatter_correct = FALSE;            /* Transmission scatter correction */
float _max_scatter_angle = 54.7F;           /* Scatter angle for TX sinogram (54.7 deg) */
float _percent_scatter = 0.035F;            /* Percent scatter present in TX sinogram (3.5%) */
float _block_mask[524288];                  /* Singles Pt src mask */

/* Define some "encoder" vs "measured" variables */
int     _min_enc_diff = MAX_POS_INT32;      /* Min diff between calc and encoder */
int     _max_enc_diff = MAX_NEG_INT32;      /* Max diff between calc and encoder */
int64_t _tot_enc_diff = 0L;                 /* Total diff between calc and encoder - for average */
int64_t _sq_enc_diff = 0L;                  /* Square diff between calc and encoder - for standard deviation */
int     _min_enc_diff_time = -1;            /*   Time that min occurred */
int     _max_enc_diff_time = -1;            /*   Time that min occurred */

/* Define parameters for histogramming types */
int _acq_mode = ACQ_COIN;               /* Set default acquisition mode */
int _bin_type = FULL_3D;                /* Set default binning type */
int _fan_beam = FALSE;                  /* Flag indicating fan beam output */
int _span = 3;                          /* Set default span */
/* Set default MAX ring diff */
int _max_rd = ((NUM_AXIAL_BLKS * BLK_AXIAL_CRYS) - 1);

int _output_mode = SinoData;            /* Set default output mode (sino) */

/* Variables for input sinogram instead of listmode data */
int _input_frame = 0;                   /* Current input frame number */
int _input_event = 0;                   /* Current input event type */
int _input_gate = 0;                    /* Current input gate */
int _input_bed = 0;                     /* Current input bed position */

/* Define a variable for "cylinder" normalization */
int _cyl_norm = FALSE;

/* Define a variable for the "type" of point source normalization */
//int _norm_type = PLANE_NORM;            /* Set default to "plane" norm */
int _norm_type = COMP_NORM;             /* Set default to "component" norm */
int _norm_sino_in = FALSE;              /* Flag for input of sinogram to gen norm */
int _norm_list_done = FALSE;            /* Flag for internal listmode of norm data */

/* Define a variable for "out-of-bounds" normalization values */
float _out_of_bounds_norm = 1.0F;       /* "Out-of-bounds" norm value is 1.0 by default */

/* Set default for handling delays */
int _delays_usage = SUBTRACT_DELAYS;

/* Define a flag indicating that singles are present in listmode stream */
int _singles_present = FALSE;
int _all_singles_present = FALSE;       /* Flag for ALL singles being present */
int _all_raw_singles_present = FALSE;   /* Flag for ALL CFDs being present */
int _reported_singles_counter = 0;      /* Reported singles count */
int _reported_raw_singles_counter = 0;  /* Reported singles count */
/* Define prompts/delays rate counters for deadtime calculation */
int _prompts_rate_samples = 0;          /* Prompts rates samples */
int64_t _current_prompts = 0L;          /* Current prompts totals */
int _delays_rate_samples = 0;           /* Delays rates samples */
int64_t _current_delays = 0L;           /* Current delays totals */

/*   and a flag for online deadtime correction */
int _deadtime_type = NoDeadTime;            /* Default is no deadtime corr */
float _system_deadtime  = DEF_DEADTIME;     /* Default system deadtime parameter */
float _time_ticks = PRF_TICKS;              /* Time marks expected per sec in listmode data */
/* Variable for the current coincicdence timing window */
float _timing_window = 0.0F;            /* Default timing window (nsecs) */
float _timing_bin_size = 0.0F;          /* Default timing bin size (nsecs) */
float _sync_cycle = 0.0F;               /* Default sync cycle (nsecs) */
/*   and "total" number of LORs */
int _total_LORs = 0;

// DFN 05/02/03 Added support for multiple gate inputs
// DFN 04/23/03 Changed to reprocess listmode file for each gate - MUST for 3D
int _gateflg = FALSE;                   /* Gating flag */
/* Set default for gating */
int _gates = 0;                         /* Number of gates in study */
int _available_gates = 0;               /* Number of input gates for current scanner model */
int _gating_bins = 1;                   /* A "static" IS a single "gate bin" */
int _cur_gating_bin = 0;                /* Current gating bin (total) */
int _output_gating_bin = 0;             /* Current output gating bin (total) */
int _new_gate = FALSE;                  /* Flag indicating "new gate" */
int _use_gating = FALSE;                /* No gating */
int _gate_accumulate = FALSE;           /* Accumulate all gates, progressively */
int _all_gates_found = FALSE;           /* Are "all" necessary gates present? */
int _gate_used[MAX_GATES] = {FALSE};    /* Gate being used in study - by "gate" */
int _gate_bins[MAX_GATES] = {0};        /* Number of gate bins for each gate */
int _gate_found[MAX_GATES] = {FALSE};   /* Has a particular gate been found? */
int _gate_cycle_time[MAX_GATES] = {0};      /* Gate cycle times */
int _next_gate_bin_time[MAX_GATES] = {0};       /* Next gate bin time */
int _cur_gate_bin[MAX_GATES] = {0};             /* Current gate bin for gate */
float _gate_bin_time[MAX_GATES] = {0.0F};       /* Gate bin time */
float _gate_start_time[MAX_GATES] = {0.0F};     /* Last gate bin time (float) */
int _gate_min_cycle[MAX_GATES] = {-1, -1};      /* Minimum gate cycle time (msecs) */
int _gate_max_cycle[MAX_GATES] = {-1, -1};      /* Minimum gate cycle time (msecs) */

Items_Info _gate_bin_info;              /* "List" of gating bins */

char _gate_descr[MAX_GATES][STRLEN];    /* Gate input descriptions */

/* Set default for dynamic framing (either by "time" or "counts") */
int _dynflg = FALSE;                    /* Default is no dynamic */
int64_t _dyn_inc = 0L;            /* Dynamic increment for "framing" */
float _lambda = 0.0F;                   /* "lambda" correction factor */

Items_Info _frame_incs;                 /* "List" of frame steps, either "time" or "counts" */
int _dyncnt = 0;                        /* Dynamic frame count */

// DFN 09/14/04 Added support for "scaling" the prompts/randoms for "estimation"
float   _randoms_scale_factor = 1.0F;   /* Scale factor for the prompts/randoms estimation due to "fractions" */

// DFN 09/11/04 Added support for gantry temperature sensors and averages
int     _temperatures_present = FALSE;      /* Flag indicating temperature measurements */
int     _temperature_sensors = 0;           /* Number of gantry temperature sensors */ 

/* Setup "time" variables for framing - NOTE that "_start_time" is 
     the first time mark value in the acquisition, "_frame_start" 
     is the time offset of the current frame, relative to "_start_time", 
     "cur_time" is the time in the current frame, relative to "_frame_start". 
     For example, if the first time mark has the value, 940, "_start_time" 
     would contain "940". If the current frame started at a time mark 
     of 1005, "_frame_start" would contain "65" (1005 - 940). If the 
     current time mark has the value, 1020, "_cur_time" would contain 
     "15" (1020 - 1005). NOTE that this values are in "milliseconds" from 
     the coincidence board. */
int _frame_count = 0;                   /* Clear frame count */
int _start_time = -1;                   /* "Clear" start time of acquisition */
int _elapsed_time = -1;                 /* "Clear" elapsed time */
int _hist_time = -1;                    /* "Clear" histogramming time */
int _gate_hist_time = -1;               /* "Clear" gating histogramming time */
int _frame_time = -1;                   /* Frame start time - relative to start */
int _cur_time = -1;                     /* Current time of THIS frame - relative */
int _prev_time = -1;                    /* Previous time */
int _frame_start = -1;                  /* Frame start time - from user */
int _rollcnt = 0;                       /* Time "rollover" count */
int _first_time_mark = -1;              /* First time mark value */
int _last_time_mark = -1;               /* Last time mark value */
/* These are for output of dynamic frames */
int _prev_start = -1;                   /* Previous frame start time, */
int _prev_duration = -1;                /*   frame duration, */
int _new_frame_time = -1;               /*   and new frame start time */
// DFN 07/23/03 Added histogram start/stop times
int _hist_start = -1;                   /* Histogramming starting offset */
int _hist_stop = -1;                    /* Histogramming stopping offset */

/* Variables used for point source positions */
int _tx_hist_on = TRUE;                 /* Flag used for "singles" TX on/off */
int _tx_head = 0;                       /* Head at point source position */
int _tx_ax = 0;                         /* Transaxial crystal */
int _tx_ay = 0;                         /* Axial crystal */
float _tx_ay_f = 0.0F;                  /* Axial crystal, as a float */
int _prev_tx_ax = -1;                   /* Previous transaxial crystal */
int _prev_tx_ay = -1;                   /* Previous axial crystal */
int _use_dwell_time = TRUE;             /* Do and use the dwell time */
int _cur_dwell_time = 0;                /* Dwell time for current "crystal" position */
int _dwell_pass = FALSE;                /* Flag indicating this is NOT the dwell pass */
int _dwell = 1;                         /* Dwell value for histogramming */
float _avg_dwell_time = 0.0F;           /* Average dwell time (msecs) */
float _tx_offset = 0.0F;                /* Amount of "offset" in position */
float _tx_rot = 0.0F;                   /* "Current" pt source rotation */
int _tx_axial = 0;                      /* "Current" pt source axial value */
int _tx0_axial = 0;                     /* Previous optical switch revs */
int _tc0_tx_time = 0;                   /* Previous TX time for rate calc t(0) */
int _tm0_tx_rot = 0;                    /* Last pt source rotation t(0) */
int _tm0_tx_axial = 0;                  /* Last pt source axial value t(0) */
int _tm0_tx_time = 0;                   /* Previous TX time for rate calc t(0) */
float _del_tx_0 = 0.0F;                 /* Rate of pt src pos */
int _tm1_tx_rot = 0;                    /* t(-1) pt source rotation */
int _tm1_tx_axial = 0;                  /* t(-1) pt source axial value */
int _tm1_tx_time = 0;                   /* t(-1) TX time for rate calc */
float _del_tx_m1 = 0.0F;                /* Rate at t(-1) of pt src pos */
int _tm2_tx_rot = 0;                    /* t(-2) pt source rotation */
int _tm2_tx_axial = 0;                  /* t(-2) pt source axial value */
int _tm2_tx_time = 0;                   /* t(-2) TX time for rate calc */
float _tx_accel = 0.0F;                 /* Current acceleration of pt src */
float _tx_delay = 0.0F;                 /* Delay in reading pt src encoder */
float _tx_delay_sq = 0.0F;              /*   and its square */
float _tx_velocity = 0.0F;              /* Average velocity */
float _tc_velocity = 0.0F;              /* Returned velocity (float) */
float _tc_accel = 0.0F;                 /* Returned acceleration (float) */
int _l_tx_velocity = 0L;               /* Returned velocity */
int _first_tx_pos = FALSE;              /* No point source info yet */
int _second_tx_pos = FALSE;             /*   not quite yet */
int _revs_per_scan = 0;                 /* Number of revolutions per scan */
int _total_scans = 0;                   /* Total number of scans */
int _rev_end = 0;                       /* Revolution to decelerate at (in) */
int _rot_end = 0;                       /* Rotation position to decelerate at */
int _rev_stop = 0;                      /* Revolution to decelerate at (out) */
int _rot_stop = 0;                      /* Rotation position to decelerate at */
int _cur_pass = 0;                      /* Current passes count */
int _next_sw = 0;                       /* Next axial position at optical sw */
int _use_optical = FALSE;               /* Optical switch indicator */
int _optical_time = 0;                  /*   and previous time */
int _optical_cnt = 0;                   /*   and optical switch count */
int _extra_optical = 0;                 /*   and extra ones */
int _reset_optical = FALSE;             /*   and reset of optical switch sensing */
int _got_optical = FALSE;               /*   and just an optical indicator */
int _enc_counter = 0;                   /* Encoder counter value */
int _hist_enc_counter = 0;              /* Encoder counter ONLY during histogramming */
int _axial_errcnt = 0;                  /* Axial error count */

// DFN 11/13/03 Added support for beginning and ending rev # for line or fixed point source */
int _line_src_begin_rev = 0;            /* Beginning rev # */
int _line_src_end_rev = 0;              /* Ending rev # at motion reversal */

// DFN 12/02/04  Added support for a fixed point source
float _fixed_tx_ay = -1.0F;             /* Negative indicates no fixed point source */

// DFN 07/14/03 Added multiplier for encoder positioning */
int _encoder_mult = 2;                  /* Multiplier for encoder positioning */
int _steps_per_rev_mult = 0;            /* Steps per rev multiplied by encoder multiplier */

// DFN 03/08/05 Added support for rotating encoder from Head 1
// DFN 07/07/03 Added for support of encoder counter
/* MOD for UBC - interim solution */
//int   _use_encoder = Src_Measured_Encoder;  /* Set for "measured" */
//int   _ignore_optical = TRUE;               /* Flag for ignoring optical switch */
int   _use_encoder = No_Other_Encoder_Present;  /* Default is "none", until one is "found" */
int   _ignore_optical = FALSE;            /* Flag for ignoring optical switch */
int   _encoder_velocity = 0;                /* Velocity in steps per sec */
float _scan_velocity = 0.0F;                /* Velocity of source (steps/"tick") */
int   _encoder_time = 0;                    /* Time of current encoder reading */
int   _prev_encoder_time = 0;               /* Time of previous encoder reading */
int   _prev_encoder_velocity = 0;           /* Previous velocity in steps per sec */
float _prev_scan_velocity = 0.0F;           /* Previous velocity of source (steps/"tick") */
int   _src_encoder = -1;                    /* Source encoder via counter */
int   _prev_src_encoder = -1;               /* Previous source encoder via counter */
int   _encoder_position = -1L;              /* Total encoder position */
int   _prev_encoder_position = -1L;         /* Previous total encoder position */
int   _cur_time_encoder_position = -1L;     /* Current time mark total encoder position */
int    _encoder_rotation = -1;              /* Src rotation position based on encoder */
int   _encoder_axial = -1;                  /* Src axial position based on encoder */
int   _encoder_reset = TRUE;                /* Flag indicating that encoder has been reset */
int   _direction_reversal = FALSE;          /* Flag indicating a direction reversal */
int   _encoder_at_optical = -1;             /* Encoder counter at last optical switch */
int   _axial_at_reset = -1;                 /* Axial position at encoder reset */

// DFN 07/21/03 Added pt src calibration code
int   _cal_pt_src = FALSE;              /* Flag indicating pt src calibration */
int   _cal_tx_ax = 0;                   /* Calibration point - transaxial crystal */
int   _cal_tx_ay = 0;                   /*                   - axial crystal */
float _cal_transaxial = 0.0F;           /* Transaxial calibration correction - fraction */
float _cal_axial = 0.0F;                /* Axial calibration correction - revolution */

int *_pt_src_Z_calib = NULL;            /* Array of Z profiles at crystals */

int _ptsrc_corr_type = TRUE;            /* Type of pt src position corr - do it... */

int _tx_time = 0;                       /* "Past" time for TX source */
int _left_time = 0;                     /* Time spent on "left" side of ring */
int _right_time = 0;                    /*   and on "right" side of ring */
int _max_rot = -1;                      /* Maximum rotation value */
int next_rot, prev_rot, rot_dir;        /* Rotation positions and direction */

/* Hyper-resolution variables */
int _hyper_res = FALSE;                 /* Hyper-resolution flag */
float _crys_tx_adj = 0.0F;              /* Adjust the transaxial position */
float _crys_ty_adj = 0.0F;              /* Adjust the axial position */

int _ptsrc_cnt = NEXT_SRC_COUNT;        /* Number of pt src positions - always output first one */
int _enc_out_cnt = NEXT_SRC_COUNT;      /* Count of encoder output messages */
int _meas_out_cnt = NEXT_SRC_COUNT;     /* Count of measured output messages */

/* Variables used for bed position */
int   _bed_motion = Static_Bed;     /* Bed motion is, by default, static */
float _horiz_bed_pos = -1.0F;       /* Horizontal bed position not known... */
float _prev_horiz_bed_pos = -1.0F;  /*   as well as the previous position */
int   _prev_horiz_bed_enc = -1;     /*   and the previous encoder pos */
float _horiz_cm_steps = -1.0F;      /* cm per bed steps - horizontal */
int   _horiz_bed_cnt = 0;           /*   count of horizontal bed positions */
float _min_horiz_bed_pos = LARGEF;  /*   minimum horizontal bed position during acquisition */
float _max_horiz_bed_pos = NLARGEF; /*   maximum horizontal bed position during acquisition */
float _min_list_horiz_bed_pos = LARGEF;  /*   minimum horizontal bed position from listmode */
float _max_list_horiz_bed_pos = NLARGEF; /*   maximum horizontal bed position from listmode */
// DFN 09/11/03 Variables for continuous bed motion
int   _horiz_cbm_frame_time = -1L;  /* Cont. bed motion "frame" starting time */
float _horiz_bed_start = -1.0F;     /* Starting horizontal bed position */
float _horiz_bed_end = -1.0F;       /*   ending horizontal bed position */
int   _horiz_bed_passes = 0;        /*   total number of passes */
int   _cur_horiz_bed_pass = 0;      /*   current number of passes */
int   _horiz_cbm_plane_steps = 0;   /*   number of horizontal CBM plane steps */
float _cur_horiz_cbm_step = -1.0F;  /*   horizontal bed position for current CBM plane step */
float _next_horiz_cbm_step = -1.0F; /*   horizontal bed position for next CBM plane step */
int   _horiz_cbm_flg = FALSE;       /*   horizontal bed cont. bed motion flag */
int   _horiz_cbm_start = FALSE;     /*   horizontal bed cont. motion started */
int   _cbm_dyn_flg = FALSE;         /*   cont. bed motion dynamic flag */
int   _cbm_dyn_inc = 1;             /*   passes for current cont. bed motion dynamic */
int   _cbm_dyn_passes = 0;          /*   current cont. bed motion dynamic passes */
int   _remaining_cbm_passes = 0;    /*   remaining cont. bed motion passes */
int   _new_horiz_cmb_step = FALSE;  /*   horizontal bed step flag */
int   _horiz_cbm_direction = NO_HORIZ_CBM;  /*   unknown horizontal direction */
int   _horiz_cbm_initial_direction = NO_HORIZ_CBM;  /*   Initial unknown horizontal direction */
int   _horiz_cbm_plane = 0;         /*   current horizontal bed plane position */
int   _horiz_bed_reverse = FALSE;   /*   flag indicating a horizontal bed motion reversal */
int   _horiz_cbm_passes = 0;        /*   number of bed passes for current frame */
int   _cbm_geo_norm = TRUE;         /*   default is to do a geometric normalization */
pComponent_Norm _pComp_Norm = NULL; /*   pointer to component normalization */

float _vert_bed_pos = -1.0F;        /* Vertical bed position not known... */
float _prev_vert_bed_pos = -1.0F;   /*   as well as the previous position */
int _prev_vert_bed_enc = -1;        /*   and the previous encoder pos */
float _vert_cm_steps = -1.0F;       /* cm per bed steps - vertical */
int _vert_bed_cnt = 0;              /*   count of vertical bed positions */
// DFN 09/11/03 Variables for vertical bed motion
float _vert_bed_start = -1.0F;     /* Starting vertical bed position */
float _vert_bed_end = -1.0F;       /*   ending vertical bed position */
int   _vert_bed_passes = 0;        /*   total number of passes */
int   _cur_vert_bed_pass = 0;      /*   current number of passes */

/* Variables for TX sinogram input and attn correction smoothing */
int _TX_sino_in = FALSE;                    /* Flag for inputting a TX sinogram */
int _Smooth = BoxCar;                       /* BoxCar smooth is current default */
int _Smooth_Iters = 0;                      /* No smoothing is current default, EXCEPT for singles */
float _Smooth_Threshold = DEF_THRESHOLD;    /* Set default threshold */
int _non_511keV_scaling = TRUE;             /* Flag indicating scaling for non-511keV */
float _non_511keV_scaling_factor = 1.0F;    /* Scaling factor for non-511keV sources */

// DFN 02/15/05 Added support for radial correction based on mu of scintillator */
float _detector_mu  = 0.877F;               /* "mu" for LSO - temporary - SHOULD be in "model" */
float _mu_slope     = 0.000945196F;         /* Linear slope for "mu" calculation based on energy */
float _mu_y_inter   = 0.504185F;            /*  and linear y-intercept */

// DFN 03/01/05 Added support for "bow-tie" consistency of attn
//int                     _attn_consist_flg = TRUE;                  /* Flag for attn consistency */
int                     _attn_consist_flg = FALSE;                  /* Flag for attn consistency */
int                     _bow_tie_iterations = DEF_BOW_TIE_ITERS;    /* Number of iterations - default */
pFourier_Rebin_Map      _pconsist_map = NULL;                         /* Pointer to mapping for consistency */

/* Flags for starting and ending frames */
int _hist_on = FALSE;                   /* Flag indicating histogramming state */
int _end_of_frame = FALSE;              /*   and one for at end of frame */


/* "Frame" variables */
int _frame = 0;                         /* "Frame" number, default = 1 */
int _event_type = TRUES;                /* Event type (SINGLES, PROMPTS, 
                                            DELAYS, TRUES) */
int _gate = 0;                          /* Gate number */
int _bed = 0;                           /* Bed number */
float _bed_offset = 0.0F;               /* Bed offset (cm) */

/* Pointer to study isotope parameters */
pIsotope_Parm   _isotope_parameters = NULL;

/* File data information pointers, headers and such */
pData_Info  _plist_info = NULL;          /* Listmode data information */
pData_Info  _pout_info = NULL;           /* Output sino/norm/attn data info */
pData_Info  _pblank_info = NULL;         /* "Blank" data information */
pData_Info  _pscat_info = NULL;          /* "Scatter" data information */

pData_Info  _pgate_info[MAX_GATES] = {NULL};    /* Listmode data structures for gating */

/* File pointer for log file */
FILE *_log_ptr = NULL;                  /* Logfile pointer */

/* DFN 08/10/04  Added support for output as "base file name" and "base" microPET data directory */
char _base_output_filename[STRLEN];
char _base_data_directory[STRLEN];
char _base_norm_dir[STRLEN];            /* "Base" normalization directory */
char _base_blank_dir[STRLEN];           /* "Base" blanks directory */

/* File pointers for "extra" information */
FILE *_eff_ptr = NULL;                  /* Crystal efficiency file pointer */
FILE *_crys_ptr = NULL;                 /* Crystal interference file ptr */
FILE *_geom_ptr = NULL;                 /* Geometric profile file ptr */
FILE *_plane_profile_ptr = NULL;        /* Plane profile file ptr */
FILE *_bin_txsrc_ptr=NULL;              /* Binary TX source position file pointer */
FILE *_bin_txcalc_ptr=NULL;             /* Binary calculated TX src pos file pointer */
FILE *_bin_offdet_ptr=NULL;             /* Binary off detector file pointer */
FILE *_txsrc_ptr = NULL;                /* TX source position file pointer */
FILE *_horiz_bed_ptr = NULL;            /* Horizontal bed pos file pointer */
FILE *_vert_bed_ptr = NULL;             /* Vertical bed pos file pointer */
FILE *_bucket_ptr = NULL;               /* TX bucket histogram, TX verify */
/* These are input files with "extra" information */
FILE *_remap_ptr = NULL;                /* Remapping data file pointer */
FILE *_dwell_time_ptr = NULL;           /* Dwell time histogram file pointer */

/* Constant file names for TX source files */
#if EXE_PROC == WINPC_EXE 
const char _ldrive[SHORT_STRLEN] = "c:";
const char _rdrive[SHORT_STRLEN] = "f:";
/* Default data directory definition */
const char _def_data_dir[] = "\\microPET\\";
/* Default normalization directory under data directory */
const char _def_norm_dir[] = "Investigators\\System Administrator\\Normalizations\\";
/* Default blanks directory under data directory */
const char _def_blank_dir[] = "Investigators\\System Administrator\\Blanks\\";
/* Test directory definition */
const char _test_dir[] = "\\test\\";
/* Binary TX source position file */
const char bin_txsrc_file[]= "txpos.dat";
/* Binary calculated TX source position file */
const char bin_txcalc_file[]= "txcalc.dat";
/* Binary off detector file */
const char bin_offdet_file[]= "offdet.dat";
/* ASCII TX scan info file */
const char txscan_info_file[]= "txscan_info.txt";
/* Detector efficiency norm file - debug mode */
const char det_norm_file[] = "det_norm.dat";
/* Input detector efficiency file - debug mode */
const char in_det_eff_file[] = "in_det_eff.dat";
#else 
const char _ldrive[SHORT_STRLEN] = "";
const char _rdrive[SHORT_STRLEN] = "";
/* Default data directory definition */
const char _def_data_dir[] = "/microPET/";
/* Default normalization directory under data directory */
const char _def_norm_dir[] = "Investigators/System Administrator/Normalizations/";
/* Default blanks directory under data directory */
const char _def_blank_dir[] = "Investigators/System Administrator/Blanks/";
/* Test directory definition */
const char _test_dir[] = "/microPET/test/";
/* Binary TX source position file */
const char bin_txsrc_file[]= "txpos.dat";
/* Binary calculated TX source position file */
const char bin_txcalc_file[]= "txcalc.dat";
/* Binary off detector file */
const char bin_offdet_file[]= "offdet.dat";
/* ASCII TX scan info file */
const char txscan_info_file[]= "txscan_info.txt";
/* Detector efficiency norm file - debug mode */
const char det_norm_file[] = "det_norm.dat";
/* Input detector efficiency file - debug mode */
const char in_det_eff_file[] = "in_det_eff.dat";
#endif

/* Some "debug" stuff */
int _debug = 0;                         /* Set debug to NONE */
int _test_crys = 0;                     /* Crystal position under "test" */
FILE *_debug_ptr = NULL;                /* A "debug" file pointer */
const char debug_file[] = "dbg_hist.txt";   /*   and its name */

#else       /* Globals (and such) available to other routines */

/* Form of the "commands" found in the command file */
extern Parm_Info _cmds_info[];

/* Define a pointer to a model structure */
extern pModel_Info         _pModel;             /* No model defined */
extern pPET_Study_Info     _pStudy;             /* No study defined */
extern pBlock_Numbering    _pBlock_Numbers;     /* Block numbering */

/* Define global variables */
extern int _packet_type;                        /* Default is "bytes" - i.e. UNKNOWN */
extern int _packet_size;                        /*    namely, 1-byte */
extern int _packet_size_x2;                     /*    namely, 2-bytes */
extern int _packet_size_x3;                     /*    namely, 3-bytes */
extern int _packet_size_x4;                     /*    namely, 4-bytes */
extern int _packet_size_x5;                     /*    namely, 5-bytes */
extern int _packet_size_x6;                     /*    namely, 6-bytes */

extern int _model;                              /* Default is "PRIMATE" */

extern int _verbose;                            /*  No "Verbose" output */ 
extern int _local;                              /* Not a "local" drive (for the TX src pos info) */
extern int64_t _sync_error_counter;             /* "sync" error counter */
extern int64_t _event_counter;                  /* Event counter */
extern int64_t _rcved_prompts;                  /* Received prompt counter */
extern int64_t _rcved_delays;                   /* Received delay counter */    
extern int64_t _prompt_counter;                 /* Prompt counter */
extern int64_t _delay_counter;                  /* Delay counter */
extern int64_t _true_counter;                   /* True counter */   
extern int64_t _unhist_prompt_counter;          /* Unhistogrammed prompt counter */   
extern int64_t _unhist_delay_counter;           /* Unhistogrammed delay counter */   
extern int64_t _unhist_true_counter;            /* Unhistogrammed true counter */
extern int64_t _scatter_counter;                /* Scatter prompt counter */
extern int64_t _scatter_delay_counter;          /* Scatter delays counter */
extern int64_t _time_counter;                   /* Time counter */
extern int64_t _tevent_counter;                 /* Total events counter */
extern int64_t _tbyte_counter;                  /* Total bytes used counter */
extern int64_t _singles_counter;                /* Total singles acquired */
extern int64_t _ptsrc_singles_counter;          /* Total "ptsrc" singles acquired */
extern int64_t _event_singles_counter;          /* Total "coincidence" singles acquired */
extern int64_t _invalid_crystal_counter;        /* Invalid crystal event counter */
extern int64_t _unk_tag_counter;                /* Unknown tag counter */
extern int64_t _unk_event_counter;              /* Unknown event counter */
extern int64_t _skip_counter;                   /* "Skipped" event counter */
extern int64_t _unused_counter;                 /* "Unused" event counter */
extern int64_t _sync_bytes_lost;                /* Lost bytes due to sync errors */

/* DFN 05/12/03 Prompt/delay rates */
extern  int     _counter_channel;               /* Counter channel */
extern  int     _rcved_count;                   /* Received count */
extern  int     _prompt_rate;                   /* Prompt rate - averaged over frame */
extern  int     _delay_rate;                    /* Delay rate - averaged over frame */
extern  int64_t _prompt_counts_total;           /* "Total" of received prompt counts */
extern  int64_t _delay_counts_total;            /* "Total" of received delay counts */
extern  int     _prompt_rcv_count;              /* Count of received prompt counts */
extern  int     _delay_rcv_count;               /* Count of received delay counts */

/* DFN 11/12/04 Added independent prompt/delay channel rates */
extern int64_t _channel_prompt_counts_total[NUM_RATE_COUNTERS];    /* Prompt rate total by channel */
extern int64_t _channel_delay_counts_total[NUM_RATE_COUNTERS];     /* Delay rate total by channel */

/* Define the histogram data structure and the listmode buffer */
extern Hist_Data   _hist_data;
//event_word64 *_listbuf;

extern int64_t _tot_coins;                 /* Histogrammed events */

/* DFN 04/23/03 Added a listbuf reset variable - i.e. gating */
extern int _listbuf_reset;                  /* Got to set it to go */

/* Define the X/Y crystal positions for the LOR and current event */
extern int _ax_head;                        /* Head for crystal A */
extern int _ax_crys;                        /* X position for crystal A */
extern int _ay_crys;                        /* Y position for crystal A */
extern int _bx_head;                        /* Head for crystal B */
extern int _bx_crys;                        /* X position for crystal B */
extern int _by_crys;                        /* Y position for crystal B */
extern int _current_event;                  /* Current event type - prompt/delay */
extern int _double_singles;                 /* Identify a double single */

extern int _tot_blks;                       /* Total number of blocks */
extern int _numheads;                       /* Variable for # of "heads" */
extern int _numblocks;                      /*   # of blocks per head */
extern int _num_trans_modules;              /* Number of transaxial modules ("buckets") */

extern int _num_axial_blks;                 /* Variable for # axial blocks */
extern int _num_trans_blks;                 /*   # transaxial blocks */

extern int _axial_crys_per_blk;             /* # of axial crystals per block */
extern int _trans_crys_per_blk;             /* # of transaxial crystals per block */
/* # of crystals per ring and module */
extern int _crys_per_ring;
extern int _crys_per_module;
/* # of axial crystals */ 
extern int _axial_crys;

/* X crystal offset for rotation and/or partial acquistion */
extern int _x_crys_offset;                  /* Default is obviously "0" */
/* Define min/max X/Y crystal values */
extern int _min_x_crys;                     /* Min X crystal */
extern int _max_x_crys;                     /* Max X crystal */
extern int _min_y_crys;                     /* Min Y crystal */
extern int _max_y_crys;                     /* Max Y crystal */

/* Flag identifying limited memory */
extern int _limited_memory;             /* Obviously, the default is FALSE */

extern int _def_projs;                  /* Default # of projection elements for current model */
extern int _study_projs;                /* Default # of projection elements in current study */
/* Default # of transaxial angles */
extern int _def_angles;

/* Number of axes */
extern int _nAxes;                      /* Initially just 1, segment 0 */
extern int _max_Z;                      /* "Maximum" sinogram planes in segment 0 */
extern int _tot_Z;                      /* Total number of sinogram planes, initially 0 */

/* Default intrinsic crystal offset */
extern int _intrinsic_crystal_offset;

/* Variables and pointers for remapping of sinograms based on mapping file */
extern int _remap;                      /* Remapping flag */
extern int _remap_projs;                /* # of projections in remapping */
extern int _remap_angles;               /* # of transaxial angles in remapping */
extern int _remap_sino_size;            /* Remapped sinogram size */
extern int _remap_sino_in;              /* Input sinogram to be remapped */
extern int *_remap_sino;                /* Pointer to remapped sinogram */
extern int *_proj_map;                  /* Pointer to map for projections */
extern int *_angle_map;                 /* Pointer to map for angles */

extern float _remap_crystal_pitch;      /* Remapped "crystal" pitch in cm */
extern float *_remap_fsino;             /* Pointer to remapped float sinogram */
extern float *_proj_frac0;              /* Pointer to fraction 0 for projections */
extern float *_proj_frac1;              /* Pointer to fraction 1 for projections */
extern float *_angle_frac0;             /* Pointer to fraction 0 for angles */
extern float *_angle_frac1;             /* Pointer to fraction 1 for angles */

/* # of "valid" points around the pt src location in "windowed" mode */
extern int _del_valid_pts;

extern float _axial_pitch;                          /* Default axial crystal pitch in mm */
extern float _trans_pitch;                          /*   transaxial crystal pitch in mm */
extern float _axial_plane_size;                     /* Default axial plane pitch in cm */
extern float _depth_of_inter;                       /*   depth of interaction */
extern float _radius;                               /* Detector radius w/ doi */
extern float _rFov;                                 /* Default radial field-of-view */
extern float _ptsrc_radius;                         /* Point source radius */
extern float _mm_per_rev;                           /* Pt src mm per revolution default */
extern int _steps_per_rev;                          /* Pt src encoder steps per rev */
extern int _src_type;                               /* Source type - point, line, maybe even RING!!! */
extern int _ptsrc_ax;                               /* Current pt src position - adjusted for intrinsic */
extern int _ptsrc_ax_offset;                        /*   Offset for "ptsrc_ax" into ptsrc corr array */
extern int _tx_scatter_file;                        /* No output transmission scatter sinogram */
extern int _tx_scatter_correct;                     /* Transmission scatter correction */
extern float _max_scatter_angle;                    /* Scatter angle for TX sinogram (54.7 deg) */
extern float _percent_scatter;                      /* Percent scatter present in TX sinogram (3.5%) */
extern float _block_mask[524288];                   /* Singles Pt src mask */

/* Define some "encoder" vs "measured" variables */
extern int     _min_enc_diff;               /* Min diff between calc and encoder */
extern int     _max_enc_diff;               /* Max diff between calc and encoder */
extern int64_t _tot_enc_diff;               /* Total diff between calc and encoder - for average */
extern int64_t _sq_enc_diff;                /* Square diff between calc and encoder - for standard deviation */
extern int     _min_enc_diff_time;          /*   Time that min occurred */
extern int     _max_enc_diff_time;          /*   Time that min occurred */

/* Define parameters for histogramming types */
extern int _acq_mode;                       /* Set default acquisition mode */
extern int _bin_type;                       /* Set default binning type */
extern int _fan_beam;                       /* Flag indicating fan beam output */
extern int _span;                           /* Set default span */
/* Set default MAX ring diff */
extern int _max_rd;

extern int _output_mode;                    /* Set default output mode (sino) */

/* Variables for input sinogram instead of listmode data */
extern int _input_frame;                   /* Current input frame number */
extern int _input_event;                   /* Current input event type */
extern int _input_gate;                    /* Current input gate */
extern int _input_bed;                     /* Current input bed position */

/* Define a variable for "cylinder" normalization */
extern int _cyl_norm;

/* Define a variable for the "type" of point source normalization */
extern int _norm_type ;                     /* Set default to "component" norm */
extern int _norm_sino_in;                   /* Flag for input of sinogram to gen norm */
extern int _norm_list_done;                 /* Flag for internal listmode of norm data */

/* Define a variable for "out-of-bounds" normalization values */
extern float _out_of_bounds_norm;           /* "Out-of-bounds" norm value is 1.0 by default */

/* Set default for handling delays */
extern int _delays_usage;

/* Define a flag indicating that singles are present in listmode stream */
extern int _singles_present;
extern int _all_singles_present;            /* Flag for ALL singles being present */
extern int _all_raw_singles_present;        /* Flag for ALL CFDs being present */
extern int _reported_singles_counter;       /* Reported singles count */
extern int _reported_raw_singles_counter;   /* Reported singles count */
/* Define prompts/delays rate counters for deadtime calculation */
extern int _prompts_rate_samples;           /* Prompts rates samples */
extern int64_t _current_prompts;            /* Current prompts totals */
extern int _delays_rate_samples;            /* Delays rates samples */
extern int64_t _current_delays;             /* Current delays totals */

/*   and a flag for online deadtime correction */
extern int _deadtime_type;                  /* Default is no deadtime corr */
extern float _system_deadtime;              /* Default system deadtime parameter */
extern float _time_ticks;                   /* Time marks expected per sec in listmode data */
/* Variable for the current coincicdence timing window */
extern float _timing_window;                /* Default timing window (nsecs) */
extern float _timing_bin_size;              /* Default timing bin size (nsecs) */
extern float _sync_cycle;                   /* Default sync cycle (nsecs) */
/*   and "total" number of LORs */
extern int _total_LORs;

// DFN 05/02/03 Added support for multiple gate inputs
// DFN 04/23/03 Changed to reprocess listmode file for each gate - MUST for 3D
extern int _gateflg;                            /* Gating flag */
/* Set default for gating */
extern int _gates;                              /* Number of gates in study */
extern int _available_gates;                    /* Number of input gates for current scanner model */
extern int _gating_bins;                        /* A "static" IS a single "gate bin" */
extern int _cur_gating_bin;                     /* Current gating bin (total) */
extern int _output_gating_bin;                  /* Current output gating bin (total) */
extern int _new_gate;                           /* Flag indicating "new gate" */
extern int _use_gating;                         /* No gating */
extern int _gate_accumulate;                    /* Accumulate all gates, progressively */
extern int _all_gates_found;                    /* Are "all" necessary gates present? */
extern int _gate_used[MAX_GATES];               /* Gate being used in study - by "gate" */
extern int _gate_bins[MAX_GATES];               /* Number of gate bins for each gate */
extern int _gate_found[MAX_GATES];              /* Has a particular gate been found? */
extern int _gate_cycle_time[MAX_GATES];         /* Gate cycle times */
extern int _next_gate_bin_time[MAX_GATES];      /* Next gate bin time */
extern int _cur_gate_bin[MAX_GATES];            /* Current gate bin for gate */
extern float _gate_bin_time[MAX_GATES];         /* Gate bin time */
extern float _gate_start_time[MAX_GATES];       /* Last gate bin time (float) */
extern int _gate_min_cycle[MAX_GATES];          /* Minimum gate cycle time (msecs) */
extern int _gate_max_cycle[MAX_GATES];          /* Minimum gate cycle time (msecs) */

extern Items_Info _gate_bin_info;               /* "List" of gating bins */

extern char _gate_descr[MAX_GATES][STRLEN];     /* Gate input descriptions */

/* Set default for dynamic framing (either by "time" or "counts") */
extern int _dynflg;                         /* Default is no dynamic */
extern int64_t _dyn_inc;                    /* Dynamic increment for "framing" */
extern float _lambda;                       /* "lambda" correction factor */

extern Items_Info _frame_incs;              /* "List" of frame steps, either "time" or "counts" */
extern int _dyncnt;                         /* Dynamic frame count */

// DFN 09/14/04 Added support for "scaling" the prompts/randoms for "estimation"
extern float   _randoms_scale_factor;       /* Scale factor for the prompts/randoms estimation due to "fractions" */

// DFN 09/11/04 Added support for gantry temperature sensors and averages
extern int     _temperatures_present;       /* Flag indicating temperature measurements */
extern int     _temperature_sensors;        /* Number of gantry temperature sensors */ 

/* Setup "time" variables for framing - NOTE that "_start_time" is 
     the first time mark value in the acquisition, "_frame_start" 
     is the time offset of the current frame, relative to "_start_time", 
     "cur_time" is the time in the current frame, relative to "_frame_start". 
     For example, if the first time mark has the value, 940, "_start_time" 
     would contain "940". If the current frame started at a time mark 
     of 1005, "_frame_start" would contain "65" (1005 - 940). If the 
     current time mark has the value, 1020, "_cur_time" would contain 
     "15" (1020 - 1005). NOTE that this values are in "milliseconds" from 
     the coincidence board. */
extern int _frame_count;                    /* Clear frame count */
extern int _start_time;                     /* "Clear" start time of acquisition */
extern int _elapsed_time;                   /* "Clear" elapsed time */
extern int _hist_time;                      /* "Clear" histogramming time */
extern int _gate_hist_time;                 /* "Clear" gating histogramming time */
extern int _frame_time;                     /* Frame start time - relative to start */
extern int _cur_time;                       /* Current time of THIS frame - relative */
extern int _prev_time;                      /* Previous time */
extern int _frame_start;                    /* Frame start time - from user */
extern int _rollcnt;                        /* Time "rollover" count */
extern int _first_time_mark;                /* First time mark value */
extern int _last_time_mark;                 /* Last time mark value */
/* These are for output of dynamic frames */
extern int _prev_start;                     /* Previous frame start time, */
extern int _prev_duration;                  /*   frame duration, */
extern int _new_frame_time;                 /*   and new frame start time */
// DFN 07/23/03 Added histogram start/stop times
extern int _hist_start;                     /* Histogramming starting offset */
extern int _hist_stop;                      /* Histogramming stopping offset */

/* Variables used for point source positions */
extern int _tx_hist_on;                     /* Flag used for "singles" TX on/off */
extern int _tx_head;                        /* Head at point source position */
extern int _tx_ax;                          /* Transaxial crystal */
extern int _tx_ay;                          /* Axial crystal */
extern float _tx_ay_f;                      /* Axial crystal, as a float */
extern int _prev_tx_ax;                     /* Previous transaxial crystal */
extern int _prev_tx_ay;                     /* Previous axial crystal */
extern int _use_dwell_time;                 /* Do and use the dwell time */
extern int _cur_dwell_time;                 /* Dwell time for current "crystal" position */
extern int _dwell_pass;                     /* Flag indicating this is NOT the dwell pass */
extern int _dwell;                          /* Dwell value for histogramming */
extern float _avg_dwell_time;               /* Average dwell time (msecs) */
extern float _tx_offset;                    /* Amount of "offset" in position */
extern float _tx_rot;                       /* "Current" pt source rotation */
extern int _tx_axial;                       /* "Current" pt source axial value */
extern int _tx0_axial;                      /* Previous optical switch revs */
extern int _tc0_tx_time;                    /* Previous TX time for rate calc t(0) */
extern int _tm0_tx_rot;                     /* Last pt source rotation t(0) */
extern int _tm0_tx_axial;                   /* Last pt source axial value t(0) */
extern int _tm0_tx_time;                    /* Previous TX time for rate calc t(0) */
extern float _del_tx_0;                     /* Rate of pt src pos */
extern int _tm1_tx_rot;                     /* t(-1) pt source rotation */
extern int _tm1_tx_axial;                   /* t(-1) pt source axial value */
extern int _tm1_tx_time;                    /* t(-1) TX time for rate calc */
extern float _del_tx_m1;                    /* Rate at t(-1) of pt src pos */
extern int _tm2_tx_rot;                     /* t(-2) pt source rotation */
extern int _tm2_tx_axial;                   /* t(-2) pt source axial value */
extern int _tm2_tx_time;                    /* t(-2) TX time for rate calc */
extern float _tx_accel;                     /* Current acceleration of pt src */
extern float _tx_delay;                     /* Delay in reading pt src encoder */
extern float _tx_delay_sq;                  /*   and its square */
extern float _tx_velocity;                  /* Average velocity */
extern float _tc_velocity;                  /* Returned velocity (float) */
extern float _tc_accel;                     /* Returned acceleration (float) */
extern int _l_tx_velocity;                 /* Returned velocity */
extern int _first_tx_pos;                   /* No point source info yet */
extern int _second_tx_pos;                  /*   not quite yet */
extern int _revs_per_scan;                  /* Number of revolutions per scan */
extern int _total_scans;                    /* Total number of scans */
extern int _rev_end;                        /* Revolution to decelerate at (in) */
extern int _rot_end;                        /* Rotation position to decelerate at */
extern int _rev_stop;                       /* Revolution to decelerate at (out) */
extern int _rot_stop;                       /* Rotation position to decelerate at */
extern int _cur_pass;                       /* Current passes count */
extern int _next_sw;                        /* Next axial position at optical sw */
extern int _use_optical;                    /* Optical switch indicator */
extern int _optical_time;                   /*   and previous time */
extern int _optical_cnt;                    /*   and optical switch count */
extern int _extra_optical;                  /*   and extra ones */
extern int _reset_optical;                  /*   and reset of optical switch sensing */
extern int _got_optical;                    /*   and just an optical indicator */
extern int _enc_counter;                    /* Encoder counter value */
extern int _hist_enc_counter;               /* Encoder counter ONLY during histogramming */
extern int _axial_errcnt;                   /* Axial error count */

// DFN 11/13/03 Added support for beginning and ending rev # for line or fixed point source */
extern int _line_src_begin_rev;             /* Beginning rev # */
extern int _line_src_end_rev;               /* Ending rev # at motion reversal */

// DFN 12/02/04  Added support for a fixed point source
extern float _fixed_tx_ay;                  /* Negative indicates no fixed point source */

// DFN 07/14/03 Added multiplier for encoder positioning */
extern int _encoder_mult;                   /* Multiplier for encoder positioning */
extern int _steps_per_rev_mult;             /* Steps per rev multiplied by encoder multiplier */

// DFN 07/07/03 Added for support of encoder counter
extern int   _use_encoder;                  /* Use rotating encoder from head, if present */
extern int   _ignore_optical;               /* Flag for ignoring optical switch */
extern int   _encoder_velocity;             /* Velocity in steps per sec */
extern float _scan_velocity;                /* Velocity of source (steps/"tick") */
extern int   _encoder_time;                 /* Time of current encoder reading */
extern int   _prev_encoder_time;            /* Time of previous encoder reading */
extern int   _prev_encoder_velocity;        /* Previous velocity in steps per sec */
extern float _prev_scan_velocity;           /* Previous velocity of source (steps/"tick") */
extern int   _src_encoder;                  /* Source encoder via counter */
extern int   _prev_src_encoder;             /* Previous source encoder via counter */
extern int   _encoder_position;             /* Total encoder position */
extern int   _prev_encoder_position;        /* Previous total encoder position */
extern int   _cur_time_encoder_position;    /* Current time mark total encoder position */
extern int   _encoder_rotation;             /* Src rotation position based on encoder */
extern int   _encoder_axial;                /* Src axial position based on encoder */
extern int   _encoder_reset;                /* Flag indicating that encoder has been reset */
extern int   _direction_reversal;           /* Flag indicating a direction reversal */
extern int   _encoder_at_optical;           /* Encoder counter at last optical switch */
extern int   _axial_at_reset;               /* Axial position at encoder reset */

// DFN 07/21/03 Added pt src calibration code
extern int   _cal_pt_src;                   /* Flag indicating pt src calibration */
extern int   _cal_tx_ax;                    /* Calibration point - transaxial crystal */
extern int   _cal_tx_ay;                    /*                   - axial crystal */
extern float _cal_transaxial;               /* Transaxial calibration correction - fraction */
extern float _cal_axial;                    /* Axial calibration correction - revolution */

extern int *_pt_src_Z_calib;               /* Array of Z profiles at crystals */

extern int _ptsrc_corr_type;                /* Type of pt src position corr - do it... */

extern int _tx_time;                        /* "Past" time for TX source */
extern int _left_time;                      /* Time spent on "left" side of ring */
extern int _right_time;                     /*   and on "right" side of ring */
extern int _max_rot;                        /* Maximum rotation value */
extern int next_rot, prev_rot, rot_dir;     /* Rotation positions and direction */

/* Hyper-resolution variables */
extern int _hyper_res;                      /* Hyper-resolution flag */
extern float _crys_tx_adj;                  /* Adjust the transaxial position */
extern float _crys_ty_adj;                  /* Adjust the axial position */

extern int _ptsrc_cnt;                      /* Number of pt src positions - always output first one */
extern int _enc_out_cnt;                    /* Count of encoder output messages */
extern int _meas_out_cnt;                   /* Count of measured output messages */

/* Variables used for bed position */
extern int   _bed_motion;                   /* Bed motion is, by default, static */
extern float _horiz_bed_pos;                /* Horizontal bed position not known... */
extern float _prev_horiz_bed_pos;           /*   as well as the previous position */
extern int   _prev_horiz_bed_enc;           /*   and the previous encoder pos */
extern float _horiz_cm_steps;               /* cm per bed steps - horizontal */
extern int   _horiz_bed_cnt;                /*   count of horizontal bed positions */
extern float _min_horiz_bed_pos;            /*   minimum horizontal bed position during acquisition */
extern float _max_horiz_bed_pos;            /*   maximum horizontal bed position during acquisition */
extern float _min_list_horiz_bed_pos;       /*   minimum horizontal bed position from listmode */
extern float _max_list_horiz_bed_pos;       /*   maximum horizontal bed position from listmode */
// DFN 09/11/03 Variables for continuous bed motion
extern int   _horiz_cbm_frame_time;         /* Cont. bed motion "frame" starting time */
extern float _horiz_bed_start;              /* Starting horizontal bed position */
extern float _horiz_bed_end;                /*   ending horizontal bed position */
extern int   _horiz_bed_passes;             /*   total number of passes */
extern int   _cur_horiz_bed_pass;           /*   current number of passes */
extern int   _horiz_cbm_plane_steps;        /*   number of horizontal CBM plane steps */
extern float _cur_horiz_cbm_step;           /*   horizontal bed position for current CBM plane step */
extern float _next_horiz_cbm_step;          /*   horizontal bed position for next CBM plane step */
extern int   _horiz_cbm_flg;                /*   horizontal bed cont. bed motion flag */
extern int   _horiz_cbm_start;              /*   horizontal bed cont. motion started */
extern int   _cbm_dyn_flg;                  /*   cont. bed motion dynamic flag */
extern int   _cbm_dyn_inc;                  /*   passes for current cont. bed motion dynamic */
extern int   _cbm_dyn_passes;               /*   current cont. bed motion dynamic passes */
extern int   _remaining_cbm_passes;         /*   remaining cont. bed motion passes */
extern int   _new_horiz_cmb_step;           /*   horizontal bed step flag */
extern int   _horiz_cbm_direction;          /*   unknown horizontal direction */
extern int   _horiz_cbm_initial_direction;  /*   Initial unknown horizontal direction */
extern int   _horiz_cbm_plane;              /*   current horizontal bed plane position */
extern int   _horiz_bed_reverse;            /*   flag indicating a horizontal bed motion reversal */
extern int   _horiz_cbm_passes;             /*   number of bed passes for current frame */
extern int   _cbm_geo_norm;                 /*   default is to do a geometric normalization */
extern pComponent_Norm _pComp_Norm;         /*   pointer to component normalization */

extern float _vert_bed_pos;                 /* Vertical bed position not known... */
extern float _prev_vert_bed_pos;            /*   as well as the previous position */
extern int _prev_vert_bed_enc;              /*   and the previous encoder pos */
extern float _vert_cm_steps;                /* cm per bed steps - vertical */
extern int _vert_bed_cnt;                   /*   count of vertical bed positions */
// DFN 09/11/03 Variables for vertical bed motion
extern float _vert_bed_start;               /* Starting vertical bed position */
extern float _vert_bed_end;                 /*   ending vertical bed position */
extern int   _vert_bed_passes;              /*   total number of passes */
extern int   _cur_vert_bed_pass;            /*   current number of passes */

/* Variables for TX sinogram input and attn correction smoothing */
extern int _TX_sino_in;                     /* Flag for inputting a TX sinogram */
extern int _Smooth;                         /* BoxCar smooth is current default */
extern int _Smooth_Iters;                   /* No smoothing is current default, EXCEPT for singles */
extern float _Smooth_Threshold;             /* Set default threshold */
extern int _non_511keV_scaling;             /* Flag indicating scaling for non-511keV */
extern float _non_511keV_scaling_factor;    /* Scaling factor for non-511keV sources */

// DFN 02/15/05 Added support for radial correction based on mu of scintillator */
extern float _detector_mu;                  /* "mu" for LSO - temporary - SHOULD be in "model" */
extern float _mu_slope;                     /* Linear slope for "mu" calculation based on energy */
extern float _mu_y_inter;                   /*  and linear y-intercept */

// DFN 03/01/05 Added support for "bow-tie" consistency of attn
extern int                     _attn_consist_flg;       /* Flag for attn consistency */
extern int                     _bow_tie_iterations;     /* Number of iterations - default */
extern pFourier_Rebin_Map      _pconsist_map;             /* Pointer to mapping for consistency */

/* Flags for starting and ending frames */
extern int _hist_on;                        /* Flag indicating histogramming state */
extern int _end_of_frame;                   /*   and one for at end of frame */


/* "Frame" variables */
extern int _frame;                          /* "Frame" number, default = 1 */
extern int _event_type;                     /* Event type (SINGLES, PROMPTS, 
                                                    DELAYS, TRUES) */
extern int _gate;                           /* Gate number */
extern int _bed;                            /* Bed number */
extern float _bed_offset;                   /* Bed offset (cm) */

/* Pointer to study isotope parameters */
extern pIsotope_Parm   _isotope_parameters;

/* File data information pointers, headers and such */
extern pData_Info  _plist_info;             /* Listmode data information */
extern pData_Info  _pout_info;              /* Output sino/norm/attn data info */
extern pData_Info  _pblank_info;            /* "Blank" data information */
extern pData_Info  _pscat_info;             /* "Scatter" data information */

extern pData_Info  _pgate_info[MAX_GATES];      /* Listmode data structures for gating */

/* File pointer for log file */
extern FILE *_log_ptr;                      /* Logfile pointer */

/* DFN 08/10/04  Added support for output as "base file name" and "base" microPET data directory */
extern char _base_output_filename[STRLEN];
extern char _base_data_directory[STRLEN];
extern char _base_norm_dir[STRLEN];             /* "Base" normalization directory */
extern char _base_blank_dir[STRLEN];            /* "Base" blanks directory */

/* File pointers for "extra" information */
extern FILE *_eff_ptr;                      /* Crystal efficiency file pointer */
extern FILE *_crys_ptr;                     /* Crystal interference file ptr */
extern FILE *_geom_ptr;                     /* Geometric profile file ptr */
extern FILE *_plane_profile_ptr;            /* Plane profile file ptr */
extern FILE *_bin_txsrc_ptr;                /* Binary TX source position file pointer */
extern FILE *_bin_txcalc_ptr;               /* Binary calculated TX src pos file pointer */
extern FILE *_bin_offdet_ptr;               /* Binary off detector file pointer */
extern FILE *_txsrc_ptr;                    /* TX source position file pointer */
extern FILE *_horiz_bed_ptr;                /* Horizontal bed pos file pointer */
extern FILE *_vert_bed_ptr;                 /* Vertical bed pos file pointer */
extern FILE *_bucket_ptr;                   /* TX bucket histogram, TX verify */
/* These are input files with "extra" information */
extern FILE *_remap_ptr;                    /* Remapping data file pointer */
extern FILE *_dwell_time_ptr;               /* Dwell time histogram file pointer */

/* Constant file names for TX source files */
extern char _ldrive[SHORT_STRLEN];
extern char _rdrive[SHORT_STRLEN];
/* Default data directory definition */
extern char *_def_data_dir;
/* Default normalization directory under data directory */
extern char *_def_norm_dir;
/* Default blanks directory under data directory */
extern char *_def_blank_dir;
/* Test directory definition */
extern char *_test_dir;
/* Binary TX source position file */
extern char *bin_txsrc_file;
/* Binary calculated TX source position file */
extern char *bin_txcalc_file;
/* Binary off detector file */
extern char *bin_offdet_file;
/* ASCII TX scan info file */
extern char *txscan_info_file;
/* Detector efficiency norm file - debug mode */
extern char *det_norm_file;
/* Input detector efficiency file - debug mode */
extern char *in_det_eff_file;

/* Some "debug" stuff */
extern int _debug;                          /* Set debug to NONE */
extern int _test_crys;                      /* Crystal position under "test" */
extern FILE *_debug_ptr;                    /* A "debug" file pointer */
extern char *debug_file;                    /*   and its name */

#endif              /* HIST_ROUTINES */

#endif              /* HIST_HEADER */

#ifdef __cplusplus
}
#endif


