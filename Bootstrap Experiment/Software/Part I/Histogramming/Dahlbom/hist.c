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
**   $Archive:   //CMSServer/PVCS/CCM/archives/Projects/Common/hist/hist.c-arc  $
**  $Workfile:   hist.c  $
**    $Author:   newport  $
**  $Revision:   1.1  $
**      $Date:   Apr 05 2005 14:25:54  $
**   $Modtime:   Apr 05 2005 10:58:06  $
**
*******************************************************************************/


/*

   hist.c
   
    This file contains the "main" routine to do histogramming 
   of listmode data of for emissions, normalizations, transmissions, 
   and blanks for microPET. This includes generation of normalization files.
   
   NOTE: microPET is a registered trademark of Concorde Microsystems, Inc.
   
    The routines contained within this file are:

            main


*/

#define HIST_ROUTINES

/*   Include header for "support". Note that ALL globals and 
    structures are defined in this header file. */
#include "hist.h"


/*Aurelien*/
#include "ran.h"
#include <time.h>

//#include "float.h"


int main(int argc, char *argv[])
{
    int i, j, Errflg, acq_mode_in, itmp, cur_view, cur_proj;
    int blankflg, listflg, outflg, cmdflg, backflg, logflg;
    int iso_flg, eff_flg, crys_flg, geom_flg, plane_profile_flg, cyl_flg, bucket_flg;
    int txsrc_flg, horiz_bed_flg, vert_bed_flg;
    int nprojs_in, nviews_in, npls_in, span_in, ring_diff_in, sino_size;
    int naxes_in, src_type_in, isotope, Data_Order, Data_Type, Data_Endian;
    int file_type, Output_Data_Type;
	
	/*Aurelien*/
	int nb_Prompt_Events;
	int nb_Delay_Events;
	int x;
	char* prompt_Boot_Coeff;
	char* delay_Boot_Coeff;
	long t;
	int nb_arg;
	char arg[2][STRLEN];
    
    int write_out, norm_type_in;
    
    int blank_offset, list_offset, out_offset, rtn_cnt;
    
    float hdr_version, out_scale, cyl_rad, half_life, branching_fraction;
    float ptsrc_radius_in, rtmp, savg, sq_savg, *fsino;
    
    char cmd_file[STRLEN], list_file[STRLEN], remap_file[STRLEN];
    char blank_file[STRLEN], out_file[STRLEN], scat_file[STRLEN];
    char eff_file[STRLEN], crys_file[STRLEN], geom_file[STRLEN];
    char plane_profile_file[STRLEN], log_file[STRLEN];
    char txsrc_file[STRLEN], horiz_bed_file[STRLEN], vert_bed_file[STRLEN];
    char Str[STRLEN], str0[STRLEN], str1[STRLEN], str2[STRLEN], str3[STRLEN], str4[STRLEN];
    char Prog_Name[STRLEN], Iso_Name[STRLEN], bucket_file[STRLEN];
    char ErrBuf[STRLEN], *TempStr, *ErrStr;
    
    /* Define string arguments returned from header lines */
    int cmds_argc;
    char cmds_argv[MAX_CMD_ARGS][STRLEN];

    
    double del_t;
    time_t t0, scan_tm, injection_tm;
    
    pHdr_File_Info phdr_file = NULL;
    pMain_Hdr_Info pmain_hdr = NULL;
    pSub_Hdr_Info psub_hdr = NULL;
    pUser_Parm pt_parm = NULL;
    
    FILE *fptr;
    
    
	

		
    /* Get "start" time */
    time(&t0);
    
    /* "Clear" error flag */
    Errflg = SUCCESS;
    
    /* Clear dynamic "_frame_incs" lists */
    Get_Float_List(NULL, &_frame_incs);
    
    /* "Clear" the input variables to defaults "PRIMATE" */
    nprojs_in = -1;                     /*   # of projections, */
    nviews_in = -1;                     /*   # of views, */
    npls_in = -1;                       /*   # of planes in Seg. 0, */
    span_in = -1;                       /*   span of output file, */
    ring_diff_in = -1;                  /*   ring difference, */
    naxes_in = -1;                      /*   # of axes, */
    src_type_in = -1;                   /*   TX src type, */
    norm_type_in = -1;                  /*   norm type, */
    
    Data_Order = -1;                    /*   output data order, */
    Data_Type = -1;                     /*   output data type, */
    Output_Data_Type = -1;              /*   FORE data type, */
    
    acq_mode_in = -1;                   /*   input acquisition mode, */
    blankflg = FALSE;                   /*   Blank file flag, */
    listflg = FALSE;                    /*   Listmode file flag, */
    outflg = FALSE;                     /*   Sinogram file flag, */
    backflg = FALSE;                    /*   background coincidences, */
    
    logflg = FALSE;                     /*   log file flag, */
    
    blank_offset = 0;                   /*   Default blank file offset */
    list_offset = 0;                    /* Default listmode file offset */
    
    out_offset = 0;                     /*   output file offset, */
    out_scale = 1.0;                    /*   output file scale factor, */
    half_life = 0.0;                    /*   no isotope half life, */
    branching_fraction = 1.0;           /*   no branching fraction, */
    
    isotope = -1;                       /*   "unknown" isotope, */
    iso_flg = FALSE;                    /*   isotope flag, */
    eff_flg = FALSE;                    /*   crys efficiency file flag, */
    crys_flg = FALSE;                   /*   crys interference file flag, */
    geom_flg = FALSE;                   /*   geometric profile file flag, */
    plane_profile_flg = FALSE;          /*   plane profile file flag, */
    bucket_flg = FALSE;                 /*   TX bucket histogram file flag, */
    txsrc_flg = FALSE;                  /*   TX source position file flag, */
    horiz_bed_flg = FALSE;              /*   Horizontal bed position file flag, */
    vert_bed_flg = FALSE;               /*   Vertical bed position file flag, */
    cyl_flg = FALSE;                    /*   cyl radius flag, */
    cyl_rad = 0.0;                      /*   cylinder radius, */
    ptsrc_radius_in = 0.0;              /*   input pt src radius, */
    _tx_delay = PT_SRC_DELAY;           /*   delay in reading pt src position, */
    _tx_delay_sq = _tx_delay * _tx_delay;   /*  and it's square, */
    
    _frame_start = -1;                   /* Start of frame, in millisecs */
    _singles_present = FALSE;           /* Clear singles present flag */
    
    /* Clear gating info */
    _all_gates_found = FALSE;                /* Is there a gate present? */
    _gating_bins = 1;               /* Number of "total" gating bins - "static" is 1 */
    for (i = 0; i < MAX_GATES; i++) {
      _gate_used[i] = FALSE;        /* Gate being used in study - by "gate" */
      _gate_bins[i] = 0;            /* Number of gate bins for each gate */
      _gate_found[i] = FALSE;       /* Gate found indicator */
      _cur_gate_bin[i] = 0;         /* Current gate bin */
      _gate_cycle_time[i] = 0;      /* Gate cycle time */
      _next_gate_bin_time[i] = 0;   /* Next gate bin time */
      _gate_bin_time[i] = 0.0;      /* Gate bin time */
      _gate_start_time[i] = 0;      /* Last gate bin time (float) */
      strcpy(_gate_descr[i], " ");  /* Empty description */
      
      /* Clear gating listmode pointers */
      _pgate_info[i] = NULL;
    }
    
    /* Get default command file name and set "Prog_Name" */
    sprintf(cmd_file, "hist.cmds");
    sprintf(Prog_Name, "%s V%07.4f %s %s", argv[0], VERSION, 
                                           __TIME__, __DATE__);
    /* Get the execute directory */       
    strcpy(Str, argv[0]);
    Get_Exec_Dir(Str, _prog_exec_dir);
    
    cmdflg = FALSE;                     /* Flag error ONLY on input cmd file */
    
    /* Print the program name and the current versions... */
    fprintf(stdout, "%s.\n", Prog_Name);
    utilities_version();
    hdr_version = file_utilities_version();
    
    /* Check for a command on the command line */
	/* Aurelien - An argument has been added: -J number of prompt events, number of randoms. Necessary to create the data structure 
	before reading the list-mode file*/
    if (argc > 1) {
      i = 1;
      while (i < argc) {
        if (argv[i][0] == '-') {
          switch (argv[i][1]) {
            case 'A':                           /* Acquisition mode */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              acq_mode_in = atoi(argv[i]);      /* Get acq mode and check it */
              if (acq_mode_in == ACQ_COIN_in) acq_mode_in = ACQ_COIN;
              else if (acq_mode_in == ACQ_SINGLES_in) acq_mode_in = ACQ_SINGLES;
              else if (acq_mode_in == ACQ_WINTXCOIN_in) acq_mode_in = ACQ_WINTXCOIN;
              else if (acq_mode_in == ACQ_TXCOIN_in) acq_mode_in = ACQ_TXCOIN;
              else Errflg = -1; 
              break;
            case 'b':                           /* Blank data file */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(blank_file, argv[i]);      /* Get blank file name */
              blankflg = TRUE;                  /* Set flag */
              break;
            case 'B':                       /* TX bucket hist file name */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(bucket_file, argv[i]);  /* Get TX bkt hist file name */
              bucket_flg = TRUE;             /* Set flag */
              break;
            case 'c':                           /* Point source norm type */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              norm_type_in = atoi(argv[i]);       /* Get type and check it */
              if ((norm_type_in != COMP_NORM) && 
                  (norm_type_in != PLANE_NORM)) Errflg = -1;
              break;
            case 'C':                           /* Norm cylinder radius */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              cyl_rad = (float) atof(argv[i]) * 10.0F;   /* Get radius in mm */
              if ((cyl_rad <= 0.0F) || (cyl_rad > _radius)) {
                Errflg = -1;
              }
              cyl_flg = TRUE;                   /* Set cylinder flag */
              break;
            case 'd':                           /* "delays" usage */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              _delays_usage = atoi(argv[i]);    /* Get usage */
              if ((_delays_usage != NO_DELAYS) && 
                  (_delays_usage != SEPARATE_DELAYS) && 
                  (_delays_usage != SUBTRACT_DELAYS) && 
                  (_delays_usage != SEPARATE_GENERATED_DELAYS) && 
                  (_delays_usage != SUBTRACT_GENERATED_DELAYS)) {
                Errflg = -1;    
              }
              break;
            case 'D':                           /* Dynamic framing, by "time" */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get dynamic time frame "list" */
              Errflg = Get_Float_List(argv[i], &_frame_incs);
              if (!Errflg) {
                _dynflg = DYNAMIC_TIME;         /* Set flag */
                /* Get first dynamic time */
                get_dynamic_incs(&_frame_incs);
              } else Errflg = -1;       
              if (_dyn_inc <= 0) Errflg = -1;   /* Check for error */
              break;
            case 'e':                           /* Efficiency file name */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(eff_file, argv[i]);        /* Get efficiency file name */
              eff_flg = TRUE;                   /* Set flag */
              break;
            case 'f':                           /* Command file name */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(cmd_file, argv[i]);        /* Get command file name */
              cmdflg = TRUE;                    /* Set flag */
              break;
            case 'F':                           /* Focus microPET */
              /* Check for Focus 120 */
              if (strcmp("-F120", argv[i]) == 0) {
                _model = FOCUS_120;             /* Set _model - "Focus 120" */
              } else {
                _model = FOCUS_220;             /* Set _model - "Focus 220" */
              }
              break;
            //case 'g':                           /* Gating */
            //  i++;                              /* Increment ptr */
            //  if (i >= argc) {      /* Check for error */
            //    Errflg = -1;
            //    break;
            //  }
            //  _gating_bins = atoi(argv[i]);           /* Get # of gate bins and check it */
            //  if (_gating_bins < 1) Errflg = -1;
            //  break;
            case 'g':                           /* Gating parameters */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get gating parameters "list" */
              Errflg = Get_Int_List(argv[i], &_gate_bin_info);
              if (!Errflg) {
                /* Setup gating info */
                Errflg = get_gating_bins(&_gate_bin_info);
                /* Check for valid gating */
                if (!Errflg) _gateflg = TRUE;                /* Set flag */
              } else Errflg = -1;
              break;
            case 'G':                           /* Geometric profile file name */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(geom_file, argv[i]);        /* Get geometric profile file name */
              geom_flg = TRUE;                   /* Set flag */
              break;
            case 'h':                           /* Histogramming "type" */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              _bin_type = atoi(argv[i]);        /* Get type and check it */
              if ((_bin_type != SSRB_in) && (_bin_type != FULL_3D_in)) 
                  Errflg = -1;
              else {
                if (_bin_type == SSRB_in) _bin_type = SSRB;
                else _bin_type = FULL_3D;
              }  
              break;
            case 'H':                           /* Isotope */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(Iso_Name, argv[i]);        /* Get isotope name */
              iso_flg = TRUE;                   /* Set flag */
              break;
            case 'i':                           /* Listmode data file */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(list_file, argv[i]);       /* Get listmode file name */
              listflg = TRUE;                   /* Set flag */
              break;
            case 'I':                           /* Crys interference file name */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(crys_file, argv[i]);       /* Get crys inter file name */
              crys_flg = TRUE;                  /* Set flag */
              break;
			  /*Aurelien*/
			  case 'J':
				i++;
				if (i>= argc){
					Errflg = -1;
					break;
				}
				itmp = Get_String_List(argv[i], &nb_arg, arg);
				if (nb_arg!=2) Errflg = -1;
				if (!Errflg){
					nb_Prompt_Events = atoi(arg[0]);
					nb_Delay_Events = atoi(arg[1]);
				}
				break;	
            case 'k':                           /* Enable TX scatter correction */
              _tx_scatter_correct = TRUE;       /* Set flag */
              break;
            case 'K':                           /* Do a TX scatter sinogram */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(scat_file, argv[i]);       /* Get command file name */
              _tx_scatter_file = TRUE;          /* Set flag */
              break;
            case 'l':                           /* logging file name */
              i++;                              /* Increment ptr */
              if (i >= argc) {                  /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(log_file, argv[i]);        /* Get log file name */
              logflg = TRUE;                    /* Set flag */
              break;
            case 'L':                           /* "Local" drive for output */
              _local = TRUE;                    /* Set flag */
              break;
            case 'm':                           /* Remapping data file */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(remap_file, argv[i]);      /* Get remapping file name */
              _remap = TRUE;                    /* Set flag */
              break;
            case 'M':                           /* Use measured, ignore optical switch */
              _ignore_optical = TRUE;           /* Set flag */
              _use_encoder = Src_Measured_Encoder;
              break;
            case 'N':                           /* Background coincidences */
              backflg = TRUE;                   /* Set flag */
              break;
            case 'o':                           /* Output output data file */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(out_file, argv[i]);        /* Get output file name */
              outflg = TRUE;                    /* Set flag */
              break;
            case 'O':                           /* Output type */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              _output_mode = atoi(argv[i]);     /* Get type and check it */
              if ((_output_mode != OUT_SINO_in) && 
                  (_output_mode != OUT_ATTN_in) &&
                  (_output_mode != OUT_NORM_in)) Errflg = -1;
              else if (_output_mode == OUT_SINO_in) _output_mode = OUT_SINO;
              else if (_output_mode == OUT_ATTN_in) _output_mode = OUT_ATTN;
              else if (_output_mode == OUT_NORM_in) _output_mode = OUT_NORM;
              break;
            case 'p':                           /* # of projections in output */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              nprojs_in = atoi(argv[i]);        /* Get # of projections */
              break;
            case 'P':                           /* Primate data */
              _model = PRIMATE;                  /* Set _model */
              break;
            case 'Q':                           /* Dynamic framing, by "counts" */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get dynamic time frame "list" */
              Errflg = Get_Float_List(argv[i], &_frame_incs);
              if (!Errflg) {
                _dynflg = DYNAMIC_COUNTS;         /* Set flag */
                /* Get first dynamic count */
                get_dynamic_incs(&_frame_incs);
              } else Errflg = -1;       
              if (_dyn_inc <= 0) Errflg = -1;   /* Check for error */
              break;
            case 'r':                           /* Ring difference */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              ring_diff_in = atoi(argv[i]); /* Get ring diff */
              break;
            case 'R':                           /* Rodent data */
              _model = RODENT;                   /* Set _model */
              break;
            case 's':                       /* Span */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              span_in = atoi(argv[i]);      /* Get span */
              break;
            case 'S':                       /* Smoothing interations */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              _Smooth_Iters = atoi(argv[i]);/* Get # of iterations */
              break;
            case 't':                       /* TX src position file name */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(txsrc_file, argv[i]);  /* Get TX src pos file name */
              txsrc_flg = TRUE;             /* Set flag */
              break;
            case 'T':               /* Set deadtime correction flag */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get type of deadtime correction */
              _deadtime_type = atoi(argv[i]);
              /* Check for valid deadtime correction */
              if ((_deadtime_type != GlobalSinglesEst) && 
                  (_deadtime_type != SinglesEst) && 
                  (_deadtime_type != RUNNING_DEADTIME)) 
                            _deadtime_type = NoDeadTime;
              break;
            case 'u':                       /* Hyper-resolution */
              _hyper_res = TRUE;            /* Set hyper */
              break;
            case 'U':                       /* Delay in msecs in reading of pt src encoder */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get delay in "msecs" (in "steps") */
              _tx_delay = (float) atof(argv[i]);
              break;
            case 'v':                       /* "Verbose" mode for output */
              _verbose = TRUE;
              break;
            case 'V':                       /* Force singles info in hdr */
              _singles_present = TRUE;
              break;
            case 'w':                       /* Coincidence timing window */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get timing window in "nsecs" */
              _timing_window = (float) atof(argv[i]);
              break;
            case 'W':                       /* +/- width of window in "windowed" mode */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get windowed width in "bins" */
              _del_valid_pts = atoi(argv[i]);
              break;
            case 'x':                       /* Pt src position correction - turn off */
              _ptsrc_corr_type = FALSE;
              break;
            case 'X':                       /* Debug value */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get debug value */
              sscanf(argv[i], "%d,%d", &_debug, &_test_crys);
              fprintf(stdout, "  Debug value: %X.\n", _debug);
              break;
            case 'y':                       /* Horizontal bed position file name */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(horiz_bed_file, argv[i]);  /* Get horiz bed pos file name */
              horiz_bed_flg = TRUE;             /* Set flag */
              break;
            case 'Y':                           /* Plane profile file name */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get plane profile file name */
              strcpy(plane_profile_file, argv[i]);
              plane_profile_flg = TRUE;         /* Set flag */
              break;
            case 'z':                       /* Vertical bed position file name */
              i++;                          /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              strcpy(vert_bed_file, argv[i]);  /* Get vert bed pos file name */
              vert_bed_flg = TRUE;             /* Set flag */
              break;
            case 'Z':                           /* Set out-of-bounds norm to zero */
              _out_of_bounds_norm = 0.0;        /* Set value to zero */
              break;
            case '0':                           /* Enable fan beam output */
              _fan_beam = TRUE;                 /* Set flag */
              break;
            case '2':                           /* UC Davis microPET II */
              _model = MICROPET2;               /* Set _model */
              break;
            case '3':                           /* +/- X crystal offset for partial acq */
              i++;                              /* Increment ptr */
              if (i >= argc) {      /* Check for error */
                Errflg = -1;
                break;
              }
              /* Get X crystal offset */
              _x_crys_offset = atoi(argv[i]);
              break;
            case '4':                               /* Limited memory flag */
              _limited_memory = TRUE;               /* Set flag */
              break;
            default:
              Errflg = -1;
              break;
          }
        } else {
          Errflg = -1;                  /* Assume it's an error */            
        }
        i++;                            /* Increment ptr */
      }
    } else {
      Errflg = -1;
    }
    
    if (Errflg == -1) {
      /* Print "correct" usage */
      fprintf(stdout, "Usage: %s -i listmode_file_name  -o output_file_name\n", 
                      argv[0]);
      fprintf(stdout, "   Optional arguments:\n"); 
      fprintf(stdout, "     -A acquistion_mode \n"); 
      fprintf(stdout, "          (0=coincidence, 1=singles, 2=windowed tx coincidence, \n"); 
      fprintf(stdout, "           3=non-windowed tx coincidence)\n");        
      fprintf(stdout, "     -b blank_file_name (for attn)\n"); 
      fprintf(stdout, "     -c pt_src_norm_type (0=component, 1=inverse)\n");
      fprintf(stdout, "     -C cylinder_radius (in cm, for cylinder normalization)\n");        
      fprintf(stdout, "     -d delays_handling \n");
      fprintf(stdout, "          (0=none, 1=separate, 2=subtract)\n");         
      fprintf(stdout, "     -D dynamic_frame_time_list (frames,secs,...)\n");
      fprintf(stdout, "     -e efficiency_file_name\n");
      fprintf(stdout, "     -f command_file_name\n");
      fprintf(stdout, "     -F (Focus model flag)\n");
      //fprintf(stdout, "     -F (Focus 220 model flag)\n");
      //fprintf(stdout, "     -F120 (Focus 120 model flag)\n");
      /* fprintf(stdout, "     -g gate,number_of_gating_bins[,gate,number_of_gating_bins]\n"); */
      fprintf(stdout, "     -h histogram_type (0=SSRB, 1=3D)\n");
      fprintf(stdout, "     -H isotope\n");
      fprintf(stdout, "     -I crystal_interference_file_name\n");
      fprintf(stdout, "     -l log_file_name\n");
      fprintf(stdout, "     -O output_type (0=sino, 1=attn, 2=norm)\n"); 
      /* fprintf(stdout, "     -O output_form (0=sino, 2=norm)\n"); */
      fprintf(stdout, "     -p #_of_projections\n");
      fprintf(stdout, "     -P (Primate model flag)\n");         
      fprintf(stdout, "     -Q dynamic_frame_counts_list (frames,counts,...)\n");
      fprintf(stdout, "     -R (Rodent model flag)\n");
      fprintf(stdout, "     -r ring_difference\n");
      fprintf(stdout, "     -s span\n");
      fprintf(stdout, "     -S smoothing_iterations (attn only)\n");
      fprintf(stdout, "     -T deadtime_correction \n");
      fprintf(stdout, "          (0=none, 1=global est., 2=CMS est.)\n");
      fprintf(stdout, "     -v (verbose messages flag)\n");
      fprintf(stdout, "     -w coincidence_timing_window (nsecs)\n");
      fprintf(stdout, "\n");
      exit(1);
    }
    
		

    /* Open log file, if needed, i.e. as EARLY as possible */
    if (logflg) {
      _log_ptr = fopen(log_file, "at");         /* Assume a text file and ALWAYS append */
      if (_log_ptr == NULL) {                 /* Check for problems */ 
        fprintf(stderr, "Error opening log file - %s.\n", 
                         log_file);
        Errflg = FAILURE;        
      } else {
        /* Add a line or 2 and additional comments */
        fprintf(_log_ptr, "\n\n#\n# Log from histogram processing\n\n");
      }
    }
    
/*  If a commands file is present, use the values from there */

    if ((fptr = fopen(cmd_file, "r")) != NULL) {
      fprintf(stdout, "Opened command file %s.\n", cmd_file);
      while((TempStr = fgets(Str, STRLEN, fptr)) != NULL) {
        i = Get_Arg_List(Str, &cmds_argc, cmds_argv, _cmds_info);
        /* For some this may be "better" */
        sscanf (Str, "%s %s %s %s %s", str0, str1, str2, str3, str4);
        /* Check and get arguments - 08/25/03 ignore "!" command lines (microPETManager) */
        if ((cmds_argv[0][0] != '#') && (cmds_argv[0][0] != '!') && (cmds_argv[0][0] != 0)) {
          /* Check for valid command arguments */
          if (i != -1) {
            //fprintf(stdout, "Current i: %d  %d  %s.\n", i, _cmds_info[i].parameter, _cmds_info[i].parmStr);
            switch (_cmds_info[i].parameter) {
              case NProjs_Cmd:                /* # of projections */
                if (cmds_argc < 2) Errflg = FAILURE;
                else nprojs_in = atoi(cmds_argv[1]);
                break;
              case Model_Cmd:                 /* Model number */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  _model = atoi(cmds_argv[1]);
                  if ((_model != PRIMATE) && (_model != RODENT) && 
                      (_model != FOCUS_220)  && (_model != FOCUS_120)) {
                    Errflg = FAILURE;
                  }
                }
                break;
              case Hist_Type_Cmd:             /* Histogramming type */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  _bin_type = atoi(cmds_argv[1]);
                  if ((_bin_type != SSRB_in) && (_bin_type != FULL_3D_in)) {
                    Errflg = FAILURE;
                  } else {
                    if (_bin_type == SSRB_in) _bin_type = SSRB;
                    else _bin_type = FULL_3D;
                  }
                }
                break;
              case Span_Cmd:                  /* Span */
                if (cmds_argc < 2) Errflg = FAILURE;
                else span_in = atoi(cmds_argv[1]);
                break;
              case Ring_Diff_Cmd:             /* Ring Difference */
                if (cmds_argc < 2) Errflg = FAILURE;
                else ring_diff_in = atoi(cmds_argv[1]);
                break;  
              case Acq_Mode_Cmd:              /* Acquisition mode */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  acq_mode_in = atoi(cmds_argv[1]);
                  if (acq_mode_in == ACQ_COIN_in) acq_mode_in = ACQ_COIN;
                  else if (acq_mode_in == ACQ_SINGLES_in) acq_mode_in = ACQ_SINGLES;
                  else if (acq_mode_in == ACQ_WINTXCOIN_in) acq_mode_in = ACQ_WINTXCOIN;
                  else if (acq_mode_in == ACQ_TXCOIN_in) acq_mode_in = ACQ_TXCOIN;
                  else Errflg = FAILURE;
                } 
                break;
              case Delays_Cmd:                /* Delays handling */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  _delays_usage = atoi(str1);
                  if ((_delays_usage != NO_DELAYS) && 
                      (_delays_usage != SEPARATE_DELAYS) && 
                      (_delays_usage != SUBTRACT_DELAYS) && 
                      (_delays_usage != SEPARATE_GENERATED_DELAYS) && 
                      (_delays_usage != SUBTRACT_GENERATED_DELAYS)) {
                    Errflg = FAILURE;    
                  }
                }
                break;
              case Output_Mode_Cmd:           /* Output mode */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  _output_mode = atoi(str1);
                  if ((_output_mode != OUT_SINO_in) && 
                      (_output_mode != OUT_ATTN_in) &&
                      (_output_mode != OUT_NORM_in)) Errflg = FAILURE;
                  else if (_output_mode == OUT_SINO_in) _output_mode = OUT_SINO;
                  else if (_output_mode == OUT_ATTN_in) _output_mode = OUT_ATTN;
                  else if (_output_mode == OUT_NORM_in) _output_mode = OUT_NORM;
                }
                break;   
              case Dynamic_Mode_Cmd:              /* Dynamic framing by "time" */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  /* Get dynamic time frame "list" */
                  Errflg = Get_Float_List(str1, &_frame_incs);
                  if (!Errflg) {
                    _dynflg = DYNAMIC_TIME;       /* Set flag */
                    /* Get first dynamic time */
                    get_dynamic_incs(&_frame_incs);
                  } else Errflg = -1;       
                  if (_dyn_inc <= 0) Errflg = FAILURE;
                }
                break;   
              case Dynamic_Counts_Cmd:            /* Dynamic framing by "counts" */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  /* Get dynamic time frame "list" */
                  Errflg = Get_Float_List(str1, &_frame_incs);
                  if (!Errflg) {
                    _dynflg = DYNAMIC_COUNTS;       /* Set flag */
                    /* Get first dynamic time */
                    get_dynamic_incs(&_frame_incs);
                  } else Errflg = -1;       
                  if (_dyn_inc <= 0) Errflg = FAILURE;
                }
                break;
              case Gates_Cmd:                     /* Gating */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  /* A specific gate input bin list: namely, 
                       gating_bins   gate,bins_per_cycle,gate,bins_per_cycle,...
                  /* Get gating bin "list" */
                  itmp = Get_String_List(Str, &cmds_argc, cmds_argv);
                  /* Check number of variables */
                  if (cmds_argc < 3) Errflg = -1;
                  else {
                    /* Setup for each gate input */
                    i = 1;
                    while ((i < cmds_argc) && (!Errflg)) {
                      itmp = atoi(cmds_argv[i]);              /* Get gate input */
                      /* Check for valid gate input */
                      if ((itmp >= 0) && (itmp < MAX_GATES)) {
                        /* Increment pointer and get the number of bins */
                        i++;
                        if (i < cmds_argc) _gate_bins[itmp] = atoi(cmds_argv[i]);
                        else Errflg = -1;
                      } else Errflg = -1;
                      if (!Errflg) {
                        /* Check for prior entry */
                        if (!_gate_used[itmp]) {
                          /* Multiply gating bins */
                          _gating_bins *= _gate_bins[itmp];
                          /* Set gate used */
                          _gate_used[itmp] = TRUE;
                          /* Increment number of gates */
                          _gates++;
                        }
                        /* Set gating flag */
                        _gateflg = TRUE;
                      }
                      /* Increment pointer */
                      i++;
                    }
                  }
                }
                break;
              case Gates_Range_Cmd:                     /* Gating range list */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  /* A specific gate input range list: namely, 
                       gating_range   gate,min_cycle,max_cycle,gate,min_cycle,max_cycle,...
                  /* Get gating bin "list" */
                  itmp = Get_String_List(Str, &cmds_argc, cmds_argv);
                  /* Check number of variables */
                  if (cmds_argc < 4) Errflg = -1;
                  else {
                    /* Setup for each gate input */
                    i = 1;
                    while ((i < cmds_argc) && (!Errflg)) {
                      itmp = atoi(cmds_argv[i]);              /* Get gate input */
                      /* Check for valid gate input */
                      if ((itmp >= 0) && (itmp < MAX_GATES)) {
                        /* Increment pointer and get the minimum cycle time */
                        i++;
                        if (i < cmds_argc) {
                          /* Get minimum gate cycle time (in msecs) */
                          rtmp = (float) atof(cmds_argv[i]) * 1000.0F;
                          if (rtmp < 0.0F) {    /* Bottom end of range */
                            _gate_min_cycle[itmp] = -1;
                          } else {
                            _gate_min_cycle[itmp] = (int) rtmp;
                          }
                        } else Errflg = -1;
                        /* Increment pointer and get the minimum cycle time */
                        i++;
                        if ((i < cmds_argc) && (!Errflg)) {
                          /* Get maximum gate cycle time (in msecs) */
                          rtmp = (float) atof(cmds_argv[i]) * 1000.0F;
                          if (rtmp < 0.0F) {    /* Bottom end of range */
                            _gate_max_cycle[itmp] = -1;
                          } else {
                            _gate_max_cycle[itmp] = (int) rtmp;
                          }
                        } else Errflg = -1;
                      } else Errflg = -1;
                      /* Increment pointer */
                      i++;
                    }
                  }
                }
                break;
              case Gates_Descr_Cmd:                     /* Gating description */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  /* A specific gate input description: namely, 
                       gate_description   gate,gate_input_description,gate,gate_input_description,...
                  /* Get gating description "list" */
                  itmp = Get_String_List(Str, &cmds_argc, cmds_argv);
                  if (itmp != FAILURE) {
                    /* Check number of variables */
                    if (cmds_argc < 3) Errflg = -1;
                    else {
                      /* Setup for each gate input */
                      i = 1;
                      while ((i < cmds_argc) && (!Errflg)) {
                        itmp = atoi(cmds_argv[i]);              /* Get gate input */
                        /* Check for valid gate input */
                        if ((itmp >= 0) && (itmp < MAX_GATES)) {
                          /* Increment pointer and get the minimum cycle time */
                          i++;
                          if (i < cmds_argc) {
                            /* Get the gate description */
                            strcpy(_gate_descr[itmp], cmds_argv[i]);
                          } else Errflg = -1;
                        } else Errflg = -1;
                        /* Increment pointer */
                        i++;
                      }
                    }
                  } else Errflg = -1;
                }
                break;
              case Isotope_Cmd:            /* Isotope */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(Iso_Name, cmds_argv[1]);
                  iso_flg = TRUE;
                }
                break;
              case Half_Life_Cmd:             /* Isotope half-life */
                if (cmds_argc < 2) Errflg = FAILURE;
                else half_life = (float) atof(cmds_argv[1]);
                break;
              case Deadtime_Cmd:              /* Deadtime correction */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _deadtime_type = atoi(cmds_argv[1]);
                /* Check for valid deadtime correction */
                if ((_deadtime_type != GlobalSinglesEst) && 
                    (_deadtime_type != SinglesEst) && 
                    (_deadtime_type != RUNNING_DEADTIME)) 
                              _deadtime_type = NoDeadTime;
                break;
              case Blank_File_Cmd:            /* Blank file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(blank_file, cmds_argv[1]);
                  blankflg = TRUE;
                }
                break;
              case Blank_Offset_Cmd:          /* Offset into blank file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else blank_offset = atoi(cmds_argv[1]);
                break;
              case Smooth_Type_Cmd:          /* Smoothing type */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _Smooth = atoi(cmds_argv[1]);
                /* Check for valid smoothing type */
                if ((_Smooth < 0) || (_Smooth >= NumConvTypes)) {
                  Errflg = FAILURE;
                }
                break;
              case Smooth_Iters_Cmd:          /* Smoothing iterations */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _Smooth_Iters = atoi(cmds_argv[1]);
                break;
              case Smooth_Threshold_Cmd:      /* Smoothing threshold */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _Smooth_Threshold = (float) atof(cmds_argv[1]);
                break;
              case TX_Scatter_Correct_Cmd:    /* TX Scatter Correction */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _tx_scatter_correct = atoi(cmds_argv[1]);
                break;
              case Scatter_Angle_Cmd:         /* Max scattering angle for profile calculation */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _max_scatter_angle = (float) atof(cmds_argv[1]);
                if (_max_scatter_angle < 0.0) _max_scatter_angle = 0.0;
                break;
              case Percent_Scatter_Cmd:       /* Percent scatter in TX sinogram */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _percent_scatter = (float) atof(cmds_argv[1]);
                if (_percent_scatter < 0.0) _percent_scatter = 0.0;
                break;
              case List_File_Cmd:             /* Listmode file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(list_file, cmds_argv[1]);
                  listflg = TRUE;
                }
                break;
              case List_Offset_Cmd:           /* Offset into listmode file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else list_offset = atoi(cmds_argv[1]);
                break;
              case Scan_File_Cmd:             /* Sinogram file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(out_file, cmds_argv[1]);
                  outflg = TRUE;
                }
                break;
              case Scan_Order_Cmd:            /* Sinogram file order */
                if (cmds_argc < 2) Errflg = FAILURE;
                else Data_Order = atoi(cmds_argv[1]);
                break;
              case Scan_Data_Type_Cmd:        /* Sinogram file data type  */
                if (cmds_argc < 2) Errflg = FAILURE;
                else Data_Type = atoi(cmds_argv[1]);
                break;
              case Scan_Endian_Cmd:           /* Sinogram file "endian" type  */
                if (cmds_argc < 2) Errflg = FAILURE;
                else Data_Endian = atoi(cmds_argv[1]);
                break;
              case Scan_Offset_Cmd:           /* Offset into output file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else out_offset = atoi(cmds_argv[1]);
                break;
              case Remap_Sino_Cmd:            /* Remapping data file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(remap_file, cmds_argv[1]);
                  _remap = TRUE;                    /* Set flag */
                }
                break;
              case Eff_File_Cmd:              /* Efficiency file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(eff_file, cmds_argv[1]);
                  eff_flg = TRUE;
                }
                break;
              case Crys_Inter_Cmd:            /* Crystal interference file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(crys_file, cmds_argv[1]);
                  crys_flg = TRUE;
                }
                break;
              case Geom_File_Cmd:              /* Geometric profile file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(geom_file, cmds_argv[1]);
                  geom_flg = TRUE;
                }
                break;
              case Log_File_Cmd:                  /* Logging file */
                // DFN 07/19/04 Check for logfile being already open */
                if (!logflg && (_log_ptr == NULL)) {
                  if (cmds_argc < 2) Errflg = FAILURE;
                  else {
                    strcpy(log_file, cmds_argv[1]);
                    logflg = TRUE;
                    /* Open log file, if needed, i.e. as EARLY as possible */
                    _log_ptr = fopen(log_file, "at");         /* Assume a text file and ALWAYS append */
                    if (_log_ptr == NULL) {                 /* Check for problems */ 
                      fprintf(stderr, "Error opening log file - %s.\n", 
                                       log_file);
                      Errflg = FAILURE;        
                    } else {
                      /* Add a line or 2 and additional comments */
                      fprintf(_log_ptr, "\n\n#\n# Log from histogram processing\n\n");
                    }
                  }
                } else {
                  sprintf(ErrBuf, "Invalid parameter in command file (logfile already open) %s: %s.", 
                                  cmd_file, Str);
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                }
                break;
              case Plane_Profile_Cmd:              /* Plane profile file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(plane_profile_file, cmds_argv[1]);
                  plane_profile_flg = TRUE;
                }
                break;
              case TX_Pos_Cmd:                /* TX src position file */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  strcpy(txsrc_file, cmds_argv[1]);
                  txsrc_flg = TRUE;
                }
                break;
              case Pt_Src_Rad_Cmd:               /* Pt src radius */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  /* Get radius in mm */
                  ptsrc_radius_in = (float) atof(cmds_argv[1]) * 10.0F;
                  if ((ptsrc_radius_in <= 0.0F) || (ptsrc_radius_in > _radius)) {
                    ptsrc_radius_in = 0.0F;
                    Errflg = FAILURE;
                  }
                }
                break;
              case Cyl_Rad_Cmd:               /* Norm cylinder radius */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  cyl_rad = (float) atof(cmds_argv[1]) * 10.0F; /* Get radius in mm */
                  if ((cyl_rad <= 0.0F) || (cyl_rad > _radius)) {
                    Errflg = FAILURE;
                  }
                  cyl_flg = TRUE;                 /* Set cylinder flag */
                }
                break;
              case Norm_Type_Cmd:                 /* Point source norm type */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  norm_type_in = atoi(cmds_argv[1]);  /* Get type and check it */
                  if ((norm_type_in != COMP_NORM) && 
                      (norm_type_in != PLANE_NORM)) {
                    Errflg = FAILURE;
                  }
                }
                break;
              case Out_Bound_Norm_Cmd:              /* "Out-of-bounds" norm value */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _out_of_bounds_norm = (float) atof(cmds_argv[1]);
                break;
              case Verbose_Cmd:               /* Verbose messages? */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _verbose = atoi(cmds_argv[1]);
                break;
              case Use_Measured_Cmd:               /* Use measured position, ignore optical */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _ignore_optical = atoi(cmds_argv[1]);
                /* If using measured, ignore encoder counter as well */
                if (_ignore_optical) _use_encoder = Src_Measured_Encoder;
                break;
              case Use_Encoder_Cmd:         /* Use encoder, if present */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _use_encoder = atoi(cmds_argv[1]);
                break;
              case Pt_Src_Cal_Cmd:                /* Pt src calibration point */
                /* Get calibration point */
                if (cmds_argc < 3) Errflg = FAILURE;
                else {
                  _cal_pt_src = TRUE;                 /* Set calibration flag */
                  _cal_tx_ax = atoi(cmds_argv[1]);    /* Transaxial crystal */
                  _cal_tx_ay = atoi(cmds_argv[2]);    /* Axial crystal */
                  _fan_beam = TRUE;                   /* Set fan beam as well */
                }
                break;
              case Pt_Src_Corr_Cmd:               /* Pt src correction values */
                /* Get calibration point */
                if (cmds_argc < 3) Errflg = FAILURE;
                else {
                  _cal_transaxial = (float) atof(cmds_argv[1]);   /* Transaxial correction */
                  _cal_axial = (float) atof(cmds_argv[2]);        /* Axial correction */
                }
                break;
              case TX_Src_Type_Cmd:               /* TX src type, if present */
                if (cmds_argc < 2) Errflg = FAILURE;
                else src_type_in = atoi(cmds_argv[1]);
                break;
              case CBM_Geo_Norm_Cmd:            /* Cont. bed motion geometric norm, if present */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _cbm_geo_norm = atoi(cmds_argv[1]);
                break;
              case Hist_Start_Cmd:               /* Histogramming start time, if present */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _hist_start = atoi(cmds_argv[1]);
                break;
              case Hist_Stop_Cmd:               /* Histogramming stop time, if present */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _hist_stop = atoi(cmds_argv[1]);
                break;
              case Debug_Cmd:                 /* Debug */
                /* Get debug value */
                if (cmds_argc < 2) Errflg = FAILURE;
                else sscanf(str1, "%d,%d", &_debug, &_test_crys);
                break;
              case Fan_Beam_Cmd:               /* Fan Beam output? */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _fan_beam = atoi(cmds_argv[1]);
                break;
              case Local_Drive_Cmd:             /* Local drive for debug output */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _local = atoi(cmds_argv[1]);
                break;
              case Non_511keV_Cmd:          /* Scaling of non-511keV sources for attn */
                if (cmds_argc < 2) Errflg = FAILURE;
                else {
                  /* Get scaling factor and set flag, if "valid" */
                  _non_511keV_scaling_factor = (float) atof(cmds_argv[1]);
                  if (_non_511keV_scaling_factor > 0.0F) {
                    _non_511keV_scaling = TRUE;
                  } else {
                    /* Clear values and don't do the scaling */
                    _non_511keV_scaling_factor = 1.0F;
                    _non_511keV_scaling = FALSE;
                  }
                }
                break;
              case Fixed_Pt_Src_Cmd:           /* Fixed pt src axial location */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _fixed_tx_ay = (float) atof(cmds_argv[1]);
                break;
              case Attn_Consist_Cmd:            /* Attn consistency processing */
                if (cmds_argc < 2) Errflg = FAILURE;
                else _attn_consist_flg = atoi(cmds_argv[1]);
                break;
              default:                        /* Invalid parameter */
                sprintf(ErrBuf, "Invalid parameter in command file %s: %s.", 
                                cmd_file, Str);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
                Errflg = FAILURE;
                break;
            }
          } else {
            sprintf(ErrBuf, "Invalid parameter in command file %s: %s.", 
                            cmd_file, Str);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            Errflg = FAILURE;
          }
        }
        /* Check for errors */
        if (Errflg != SUCCESS) break;
      }
      fclose(fptr);
      if (Errflg != SUCCESS) {
        sprintf(ErrBuf, "Invalid parameter in command file %s: %s.", 
                        cmd_file, Str);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        exit(1);
      }
    } else if (cmdflg) {
      sprintf(ErrBuf, "Command file, %s, does not exist.", cmd_file);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      exit(1);
    } else {
      fprintf(stderr, "%s command file does not exist, continuing.\n", cmd_file);
    }

    
    // DFN 07/019/04 Moved opening of log file to as EARLY as possible
    /* Open log file, if needed */
    //if (logflg) {
    //  _log_ptr = fopen(log_file, "at");         /* Assume a text file and ALWAYS append */
    //  if (_log_ptr == NULL) {                 /* Check for problems */ 
    //    fprintf(stderr, "Error opening log file - %s.\n", 
    //                     log_file);
    //    Errflg = FAILURE;
    //  } else {
    //    /* Add a line or 2 and additional comments */
    //    fprintf(_log_ptr, "\n\n#\n# Log from histogram processing\n\n");
    //  }
    //}




	/*Aurelien - Creates the booststrap drawing coefficients*/ 
	

	prompt_Boot_Coeff = (char *)malloc(nb_Prompt_Events*sizeof(char));
	delay_Boot_Coeff = (char *)malloc(nb_Delay_Events*sizeof(char));


		for (i=0;i<nb_Prompt_Events;++i)
			prompt_Boot_Coeff[i]=0;

		for (i=0;i<nb_Delay_Events;++i)
			delay_Boot_Coeff[i]=0;

		t = -(unsigned)time( NULL );
		printf("%d",t);
		
		for (i=0;i<nb_Prompt_Events;++i){
			x = (unsigned int) nb_Prompt_Events * ran2(&t);
			prompt_Boot_Coeff[x]++;
			//printf("%d ", prompt_Boot_Coeff[x]);
		}
		
		t = -(unsigned)time( NULL );
		printf("%d",t);

		for (i=0;i<nb_Delay_Events;++i){
			x = (unsigned int) nb_Delay_Events * ran2(&t);
			// printf("%d\n", x);
			delay_Boot_Coeff[x]++;
		}
    
    // DFN 08/31/04  Added support in Windows for getting the base microPET directory
    ErrStr = Get_Data_Directory(_base_data_directory);
    if (ErrStr != NULL) {
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
      fprintf(stderr, "%s\n", ErrStr);
      exit(1);   
    }

	



	/* Check for dynamic framing */		
    if (_dynflg) {
      write_out = WRITE_MULTI;
      sprintf(ErrBuf, " Dynamic frames enabled.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    } else {
      write_out = WRITE_ONLY;
    }
    
    /* Check for input and output files */
    if (!listflg || !outflg) {
      sprintf(ErrBuf, "Missing input and/or output file name.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      exit(1);
    }
    
    /* DFN 08/10/04  Create a "base" output filename */
    strcpy(_base_output_filename, out_file);
    
    /* Check for blank file for attn output */
    if ((_output_mode == AttnData) && !blankflg) {
      sprintf(ErrBuf, "Missing blank file name for attn processing.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      exit(1); 
    }
    
    /* Check for attn output and blank file input for TX scatter correction */
    if (_tx_scatter_correct && (_output_mode != AttnData) && !blankflg) {
      if (_log_ptr != NULL) {
        fprintf(_log_ptr, "No blank file input or not attenuation correction output.\n");
        fprintf(_log_ptr, "  TX scatter correction disabled.\n");
      }
      fprintf(stderr, "No blank file input or not attenuation correction output.\n");
      fprintf(stderr, "  TX scatter correction disabled.\n");
      _tx_scatter_correct = FALSE;          /* Disable TX scatter correction */
    }
    /* Turn off output scatter correction file */
    if (!_tx_scatter_correct && _tx_scatter_file) {
      sprintf(ErrBuf, "  No output TX scatter correction file.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      _tx_scatter_file = FALSE;             /* Disable output of TX scatter correction */
    }
    
    /* Get model information, just for initialization */
    _pModel = Get_Header_Model_Info(list_file);
    /* Check for no model (or header), if not, use global "_model", and get information */
    if (_pModel == NULL) {
      _pModel = Get_Model_Info(_model);
      /* Check for no model, if not, set to PRIMATE, and get information */
      if (_pModel == NULL) {
        _model = PRIMATE;
        _pModel = Get_Model_Info(_model);
      }
    } else _model = _pModel->model;             /* Get model number */
    
    sprintf(ErrBuf, " Processing file as %s data.", _pModel->model_name);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
    
    /* Set default parameters based on input "model" */
    _axial_crys_per_blk = _pModel->axial_crystals_per_block;    /* # of axial crystals */
    _trans_crys_per_blk = _pModel->transaxial_crystals_per_block; /* # of transaxial crystals */
    _num_axial_blks = _pModel->axial_blocks;                /* # axial blocks */
    _num_trans_blks = _pModel->transaxial_blocks;           /* Default # of trans. blks */
    _def_projs = _pModel->default_projections;              /* Default # of projections */
    _study_projs = _pModel->default_projections;            /* Default # of projections */
    _axial_pitch = _pModel->axial_crystal_pitch * 10.0F;     /* Default axial bin size (mm) */
    _trans_pitch = _pModel->transaxial_crystal_pitch * 10.0F;  /* Default bin size (mm) */
    _intrinsic_crystal_offset = _pModel->intrinsic_crystal_offset; /* Intrinsic offset */
    _depth_of_inter = _pModel->depth_of_interaction * 10.0F;   /*   depth of interaction (mm) */
    /* Detector radius w/ doi */
    _radius = ((_pModel->radius * 10.0F) + _depth_of_inter);
    _rFov = _pModel->rFov * 10.0F;                           /* Radial FOV (mm) */
    _ptsrc_radius = _pModel->src_radius * 10.0F;          /* Point source radius (mm) */
    _steps_per_rev = _pModel->src_steps_per_rev;         /* Pt src encoder steps */
    _mm_per_rev = _pModel->src_cm_per_rev * 10.0F;          /* Pt src axial "step" (mm) */
    _system_deadtime = _pModel->system_deadtime;            /* Get system deadtime */
    /* Get number of crystals per ring */
    _crys_per_ring = (_num_trans_blks * _trans_crys_per_blk);
    /*  and total number of blocks */
    _tot_blks = _num_axial_blks * _num_trans_blks;
    /*  and number of axial crystals */
    _axial_crys = _num_axial_blks * _axial_crys_per_blk;
    
    /* Define a "default" maximum ring difference */
    _max_rd = ((_num_axial_blks * _axial_crys_per_blk) - 1);
    
    // DFN 07/21/03 Added support for pt src calibration
    if (_cal_pt_src) {
      if (_log_ptr != NULL) {
        fprintf(_log_ptr, " For pt src calibration, span = 3 and maximum ring difference = 1.\n");
        fprintf(_log_ptr, "   Pt src calibrated at transaxial crystal %d and axial crystal %d.\n", 
                        _cal_tx_ax, _cal_tx_ay);
      }
      fprintf(stdout, " For pt src calibration, span = 3 and maximum ring difference = 1.\n");
      fprintf(stdout, "   Pt src calibrated at transaxial crystal %d and axial crystal %d.\n", 
                      _cal_tx_ax, _cal_tx_ay);
      span_in = 3;
      ring_diff_in = 1;
      /* Get pt src corrections in "model" form */
      _cal_transaxial *= (float) _pModel->src_steps_per_rev;
      _cal_axial *= (float) _pModel->src_steps_per_rev;
    }
    
    /* Check for input max ring diff and span, for initialization */
    if (_bin_type == SSRB) {    /* For SSRB, span may change things */
      if (ring_diff_in != -1) _max_rd = ring_diff_in;
      else _max_rd = _pModel->default_ring_difference_SSRB;
      if (span_in != -1) {
        _span = span_in;                    /* Get input value */
        _max_rd = (_span - 1) / 2;          /*   and get "new" ring diff */
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, " For SSRB, input span overrides max ring difference.\n");
          fprintf(_log_ptr, "   Span: %d   Max Ring Difference: %d.\n", 
                           _span, _max_rd);
        }
        fprintf(stdout, " For SSRB, input span overrides max ring difference.\n");
        fprintf(stdout, "   Span: %d   Max Ring Difference: %d.\n", 
                         _span, _max_rd);
      } else _span = _pModel->default_span_SSRB;        /* Otherwise, "find" it */ 
    } else {            /* For 3D, just check it and use it */
      if (ring_diff_in != -1) _max_rd = ring_diff_in;
      else _max_rd = _pModel->default_ring_difference_3D;
      if (span_in != -1) _span = span_in; 
      else _span = _pModel->default_span_3D;
    }
    
    /* Check for valid span */
    if (_span < 1) _span = 3;           /* Set it to default */
    
    /* Insure a "valid" maximum ring difference for the given span */
    naxes_in = ((_max_rd + (_span / 2)) / _span) + 1;
    _max_rd = ((naxes_in - 1) * _span) + (_span / 2);
    /* Check to make sure that the maximum ring difference is "valid" */
    if (_max_rd >= _axial_crys) _max_rd = _axial_crys - 1;
    
    // DFN 09/12/03 No longer "read" the isotope information file - it's a "passed" filename
    /* Read the "local" isotope information file */
    //ErrStr = Fill_Isotope_Info();
    /* No "local" isotope info, just continue... */
    //if (ErrStr != NULL) {   /* Check for problems... */
    //  if (_log_ptr != NULL) {
    //    fprintf(_log_ptr, "%s\n", ErrStr);
    //    fprintf(_log_ptr, "Continuing with internal isotope information.\n"); 
    //  }
    //  fprintf(stdout, "%s\n", ErrStr);
    //  fprintf(stdout, "Continuing with internal isotope information.\n");  
    //}
    /* Check for input isotope and if it's there, get data... */
    if (iso_flg) {
      /* Check the list */
      isotope = Find_Isotope_Arg(Iso_Name, _Isotopes);
      if (isotope < 0) {
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, "Unknown isotope: %s.\n", Iso_Name);
          fprintf(_log_ptr, "Continuing without isotope information.\n");
        }
        fprintf(stderr, "Unknown isotope: %s.\n", Iso_Name);
        fprintf(stderr, "Continuing without isotope information.\n");
        iso_flg = FALSE;
      } else {
        /* Get half life in secs */
        half_life = _Isotopes[isotope].half_life;
        branching_fraction = _Isotopes[isotope].branching_fraction;
      }
    }
    
    
    sprintf(ErrBuf, "Message: (%s) Beginning processing on %s", Prog_Name, list_file);
    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
    fprintf(stdout, "%s\n", ErrBuf);
                      
    /* A couple for hyper-resolution */
    _crys_tx_adj = _trans_pitch;                /* Get "real" pitches */
    _crys_ty_adj = _axial_pitch;
    /* Check for input pt src radius */
    if (ptsrc_radius_in != 0.0) _ptsrc_radius = ptsrc_radius_in;
    /* Get number of "default" angles based on transaxial 
       blocks and crystals */
    _def_angles = (_num_trans_blks * _trans_crys_per_blk) / 2;
    
    /* Get the bed position parameters */
    _horiz_cm_steps = _pModel->bed_horiz_cm_per_step;
    _vert_cm_steps = _pModel->bed_vert_cm_per_step;
    
    /* Get input file type */
    file_type = Get_Header_File_Type(list_file);
    
    // DFN 02/24/05  Added support for a "study" structure, useful in MANY ways */
    _pStudy = (pPET_Study_Info) malloc(sizeof(PET_Study_Info));
    if (_pStudy == NULL) {
      sprintf(ErrBuf, " Memory allocation error for PET study structure: %ul bytes.", 
                      sizeof(PET_Study_Info));
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      Errflg = FAILURE;     
    }
    
    if (!Errflg) {
      if (_verbose) fprintf(stdout, "Opening input data file.\n");
      /* Check for TX (for attn) or Blank (for norm) sinogram input */
      if (((file_type == SinoData) || (file_type == BlankData) || (file_type == NormData)) && 
          ((_output_mode == AttnData) || (_output_mode == NormData) || _remap)) {
        if (_verbose) {
          if (_output_mode == AttnData) {
            sprintf(ErrBuf, "TX sinogram input (attn) - closing input data file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s\n", ErrBuf);
          } else if (_output_mode == NormData) {
            sprintf(ErrBuf, "Blank sinogram input (norm) - closing input data file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s\n", ErrBuf);
          } else {
            sprintf(ErrBuf, "Sinogram input (remapping) - closing input data file.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s\n", ErrBuf);
          }
        }
        /* Initialize access to data file and info structure - READ_ONLY */
        _plist_info = Init_Data_File(list_file, READ_ONLY, ErrBuf);
        if (_plist_info == NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          Errflg = FAILURE;     
        } else {
          /* Get pointers to headers, etc. */
          phdr_file = &_plist_info->hdr_file;
          pmain_hdr = &_plist_info->main_hdr;
          psub_hdr = &_plist_info->sub_hdr;
        }
        /* Set some appropriate flags */
        if (_output_mode == AttnData) {
          /* Set flag for TX input */
          _TX_sino_in = TRUE;
        } else if (_output_mode == NormData) {
          /* Set flag for Blank input */
          _norm_sino_in = TRUE;
        } else {
          /* Set flag for sinogram remapping */
          _remap_sino_in = TRUE;
        }
      } else {
        /* Initialize access to listmode data file and info structure */
        _plist_info = Init_List_Mode(list_file, _model, ErrBuf);
        if (_plist_info == NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          Errflg = FAILURE;
        } else {
          /* Check for valid header file */
          phdr_file = &_plist_info->hdr_file;
          pmain_hdr = &_plist_info->main_hdr;
          psub_hdr = &_plist_info->sub_hdr;
          if (!phdr_file->hdr_exists) {
            /* No header file, set some parameters */
            /*   and set the file type */
            file_type = pmain_hdr->file_type;
            /* Acquisition mode */
            if (acq_mode_in == -1) {
              /* Nothing input, so base it on the "output mode" */
              switch (_output_mode) {
                case SinoData:
                default:
                  pmain_hdr->acquisition_mode = Emission_Acq;
                  break;
                case AttnData:
                  pmain_hdr->acquisition_mode = Singles_TX_Acq;
                  break;
                case NormData:
                  /* Check for a "cylinder" normalization */
                  if (cyl_flg) {
                    pmain_hdr->acquisition_mode = Emission_Acq;
                  } else {
                    if ((_model == MICROPET2) || backflg) {
                      pmain_hdr->acquisition_mode = Emission_Acq;
                    } else {
                      pmain_hdr->acquisition_mode = Blank_Acq;
                    }
                  }
                  break;
              }
            } else {
              /* Otherwise, it should be "acq_mode_in"... */
              pmain_hdr->acquisition_mode = acq_mode_in;
            }
          }
        }
      }
    }
    
    /* Check and make sure it's a "listmode" file */
    if ((file_type != ListModeData) && 
          !_TX_sino_in && !_norm_sino_in && !_remap_sino_in && !Errflg) {
      sprintf(ErrBuf, "File is NOT a valid input data file - %s.", 
                      list_file);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
      Errflg = FAILURE;  
    }
    
    /* Check for no errors so far */
    if (!Errflg) {
      /* Setup global variables from main header */
      _model = pmain_hdr->model;           /* Model "number" */
      
      _frame = pmain_hdr->total_frames;     /* Number of frames */
      /* Acquisition mode */
      _acq_mode = pmain_hdr->acquisition_mode;
      /* Check for isotope and if it's there, get data... */
      if (iso_flg) {
        strcpy(pmain_hdr->isotope, Iso_Name);
        /* Fill in half life and branching fraction */
        pmain_hdr->isotope_half_life = half_life;
        pmain_hdr->isotope_branch = branching_fraction;
        isotope = Find_Isotope_Arg(pmain_hdr->isotope, _Isotopes);
        if (isotope >= 0) _isotope_parameters = &_Isotopes[isotope];
        /* DFN 07/26/04 Added check for "singles" isotopes */
        if ((isotope < 0) && (_acq_mode == ACQ_SINGLES)) {
          isotope = Find_Isotope_Arg(pmain_hdr->isotope, _Gamma_Isotopes);
          if (isotope >= 0) _isotope_parameters = &_Gamma_Isotopes[isotope];
        }
        if (isotope < 0) {
          if (_log_ptr != NULL) {
            fprintf(_log_ptr, "Unknown or no isotope: %s.\n", Iso_Name);
            fprintf(_log_ptr, "Continuing with input isotope information.\n");
          }
          fprintf(stdout, "Unknown or no isotope: %s.\n", Iso_Name);
          fprintf(stdout, "Continuing with input isotope information.\n");
        }
      } else {
        isotope = Find_Isotope_Arg(pmain_hdr->isotope, _Isotopes);
        if (isotope >= 0) _isotope_parameters = &_Isotopes[isotope];
        /* DFN 07/26/04 Added check for "singles" isotopes */
        if ((isotope < 0) && (_acq_mode == ACQ_SINGLES)) {
          isotope = Find_Isotope_Arg(pmain_hdr->isotope, _Gamma_Isotopes);
          if (isotope >= 0) _isotope_parameters = &_Gamma_Isotopes[isotope];
        }
        /* Check for half-life AND branching fraction in header, first */
        if ((pmain_hdr->isotope_half_life != 0.0F) && (pmain_hdr->isotope_branch != 0.0F)) {
          iso_flg = TRUE;
          /* Get half life in secs */
          half_life = pmain_hdr->isotope_half_life;
          branching_fraction = pmain_hdr->isotope_branch;
        } else {
          /* Use default parameters */
          if (isotope < 0) {
            if (_log_ptr != NULL) {
              fprintf(_log_ptr, "Unknown or no isotope: %s.\n", Iso_Name);
              fprintf(_log_ptr, "Continuing without isotope information.\n");
            }
            fprintf(stdout, "Unknown or no isotope: %s.\n", Iso_Name);
            fprintf(stdout, "Continuing without isotope information.\n");
            iso_flg = FALSE;
          } else {
            iso_flg = TRUE;
            /* Get half life in secs */
            half_life = _isotope_parameters->half_life;
            branching_fraction = _isotope_parameters->branching_fraction;
          }
        }
      }
      /* Transaxial crys/block */
      _trans_crys_per_blk = pmain_hdr->transaxial_crystals_per_block;
      /* Axial crys/block */
      _axial_crys_per_blk = pmain_hdr->axial_crystals_per_block;
      /* Intrinsic crystal offset (crystals) */
      _intrinsic_crystal_offset = pmain_hdr->intrinsic_crystal_offset;
      /* Transaxial blocks */
      _num_trans_blks = pmain_hdr->transaxial_blocks;
      /* Axial blocks */
      _num_axial_blks = pmain_hdr->axial_blocks;
      /* Transaxial crystal pitch (cm) to (mm) */
      _trans_pitch = pmain_hdr->transaxial_crystal_pitch * 10.0F;
      /* Axial crystal pitch (cm) to (mm) */
      _axial_pitch = pmain_hdr->axial_crystal_pitch * 10.0F;
      /* Ring radius including depth-of-interaction (cm) to (mm) */
      _radius = (pmain_hdr->radius + pmain_hdr->depth_of_interaction) * 10.0F;
      /* Radial field-of-view (cm) to (mm) */
      _rFov = pmain_hdr->rFov * 10.0F;
      /* Pt src radius (cm) to (mm) */
      _ptsrc_radius = pmain_hdr->src_radius * 10.0F;
      /* Pt src steps per revolution */
      _steps_per_rev = pmain_hdr->src_steps_per_rev;
      /* Pt src axial "step" (mm) */
      _mm_per_rev = pmain_hdr->src_cm_per_rev * 10.0F;
      // DFN 07/14/03 Added multiplier for encoder positioning
      _steps_per_rev_mult = _encoder_mult * _steps_per_rev;
      /* TX src type */
      if (src_type_in != -1) {
        _src_type = src_type_in;
      } else {
        _src_type = pmain_hdr->src_type;
      }
      
      /* Check for listmode input vs others */
      if (file_type == ListModeData) {
        /* Default number of projections */
        _def_projs = pmain_hdr->default_projections;
        _study_projs = pmain_hdr->default_projections;
        /* Default number of transaxial angles */
        _def_angles = pmain_hdr->default_transaxial_angles;
        /* Now use any input values to get "true" overall parameters, if needed */
        if (nprojs_in != -1) _study_projs = nprojs_in; /* # of projections, */
        /* Acquisition mode, command line/file overrides header, if ListMode */
        if (acq_mode_in != -1) {
          _acq_mode = acq_mode_in;
        }
        /* Check for a continuous bed motion study */
        if (pmain_hdr->bed_motion == Cont_Bed_Motion) {
          _horiz_cbm_flg = TRUE;                    /* Set flag */
        }
      } else {          /* Assume that the "dimensions" are filled in, i.e. sinogram input */
        /* Default number of projections */
        _study_projs = pmain_hdr->x_dim;
        /* Default number of transaxial angles */
        _def_angles = pmain_hdr->y_dim;
        /* Setup other parameters based on sinogram header */
        _acq_mode = pmain_hdr->acquisition_mode;
        _bin_type = pmain_hdr->rebinning_type;
        _span = pmain_hdr->span;
        _max_rd = pmain_hdr->ring_difference;
        if ((span_in != -1) || (ring_diff_in != -1) || 
            (nprojs_in != -1) || (acq_mode_in != -1)) {
          if (_log_ptr != NULL) {
            fprintf(_log_ptr, "Input data files contains sinogram data.\n");
            fprintf(_log_ptr, "  Therefore, input acquisition mode, span, ring difference, and/or projections are not used.\n");
            fprintf(_log_ptr, "  Continuing with parameters from input sinogram data file.\n");
          }
          fprintf(stderr, "Input data files contains sinogram data.\n");
          fprintf(stderr, "  Therefore, input acquisition mode, span, ring difference, and/or projections are not used.\n");
          fprintf(stderr, "  Continuing with parameters from input sinogram data file.\n");
        }
      }
      // DFN 08/10/04 Get "input" bed motion
      _bed_motion = pmain_hdr->bed_motion;
      
      /* Get model information for histogramming, etc. */
      _pModel = Get_Model_Info(_model);
      /* Check for new model, if it is, set model information */
      if (_pModel == NULL) {
        /* Get next "available" model information structure */
        _pModel = Get_Model_Info(0);
        /* Set default parameters based on input "model" */
        _pModel->axial_crystals_per_block = _axial_crys_per_blk;    /* # of axial crystals */
        /* # of transaxial crystals */
        _pModel->transaxial_crystals_per_block = _trans_crys_per_blk;
        _pModel->axial_blocks = _num_axial_blks;                /* # axial blocks */
        _pModel->transaxial_blocks = _num_trans_blks;           /* Default # of trans. blks */
        /* Get number of transaxial modules */
        _pModel->virtual_transaxial_modules = _num_trans_modules;
        _pModel->default_projections = _def_projs;              /* Default # of projections */
        _pModel->axial_crystal_pitch = _axial_pitch / 10.0F;     /* Default axial bin size (mm) */
        _pModel->transaxial_crystal_pitch = _trans_pitch / 10.0F;  /* Default bin size (mm) */
        /* Intrinsic offset */
        _pModel->intrinsic_crystal_offset = _intrinsic_crystal_offset;
        /* Depth of interaction (mm) */
        _pModel->depth_of_interaction = _depth_of_inter / 10.0F;
        _pModel->rFov = _rFov / 10.0F;                           /* Radial FOV (mm) */
        _pModel->src_radius = _ptsrc_radius / 10.0F;          /* Point source radius (mm) */
        _pModel->src_steps_per_rev = _steps_per_rev;         /* Pt src encoder steps */
        _pModel->src_cm_per_rev = _mm_per_rev / 10.0F;          /* Pt src axial "step" (mm) */
        _pModel->system_deadtime = _system_deadtime;            /* System deadtime */
      }
      
      /* Get timing window and other "model" timing info */
      _timing_window = pmain_hdr->timing_window;
      _timing_bin_size = _pModel->timing_bin_size;
      _sync_cycle = _pModel->sync_cycle_time;
      /* Get system deadtime */
      _system_deadtime = _pModel->system_deadtime;
      /* Get number of gantry temperature sensors */
      _temperature_sensors = _pModel->gantry_temperature_sensors;
      /* Check for cont. bed motion - for now ;) */
      if (_acq_mode == Cont_Motion_Acq) _acq_mode = ACQ_COIN;
      
      /* If acquisition mode is "singles", there are no "delays" */
      if (_acq_mode == ACQ_SINGLES) _delays_usage = NO_DELAYS;
      /* Get axial plane size */
      _axial_plane_size = pmain_hdr->axial_plane_size;
      
      if (_horiz_cbm_flg && _dynflg) {
        _dynflg = NO_DYNAMIC;                   /* Turn "dynamic" by time/counts "OFF" */
        _cbm_dyn_flg = TRUE;                    /* Turn "dynamic" cont. bed motion "ON" */
      }
    }
    /* If acquisition mode is "singles", there are no "delays" */
    if (_acq_mode == ACQ_SINGLES) _delays_usage = NO_DELAYS;
    /* Get number of crystals per ring */
    _crys_per_ring = (_num_trans_blks * _trans_crys_per_blk);
    /*  and total number of blocks */
    _tot_blks = _num_axial_blks * _num_trans_blks;
    /*  and number of axial crystals */
    _axial_crys = _num_axial_blks * _axial_crys_per_blk; 
    /* Get number of transaxial modules */
    _num_trans_modules = _pModel->virtual_transaxial_modules;
    /* Get number of crystals per module */
    _crys_per_module = _crys_per_ring / _num_trans_modules;
    
    /* Check for valid TX src type */
    if (!Errflg && (_acq_mode != ACQ_COIN) && (_src_type != Unknown_TXSrcType) && 
        (_src_type != TX_PtSrc) && (_src_type != TX_LineSrc)) {
      sprintf(ErrBuf, "Invalid TX source type - histogramming stopped.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      Errflg = FAILURE;
    }
    /* Check for valid TX src type and acquisition mode */
    /*
    if (!Errflg && (_acq_mode == ACQ_SINGLES) && (_src_type == TX_LineSrc)) {
      sprintf(ErrBuf, "TX line source CANNOT be histogrammed as singles - histogramming stopped.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      Errflg = FAILURE;
    }
    */
    
    /* Get number of possible gate inputs */
    _available_gates = _pModel->gate_inputs;
    /* Check for gating */
    if ((_gating_bins > 1) && !Errflg) {
      /* Make sure it's a listmode data file */
      if (file_type == ListModeData) {
        _use_gating = TRUE;
        if (_gates == 1) {
          for (i = 0; i < _available_gates; i++) {
            if (_gate_used[i]) {
              sprintf(ErrBuf, " Gating enabled on gate %d with %d gate bins.", 
                              i, _gate_bins[i]);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stdout, "%s\n", ErrBuf);
              break;
            }
          }
        } else {
          itmp = FALSE;
          for (i = 0; i < _available_gates; i++) {
            if (_gate_used[i]) {
              if (itmp) {
                sprintf(ErrBuf, "on gate %d with %d gate bins.", i, _gate_bins[i]);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stdout, "%s\n", ErrBuf);
              } else {
                sprintf(ErrBuf, " Gating enabled on gate %d with %d gate bins and ", i, _gate_bins[i]);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stdout, "%s\n", ErrBuf);
                itmp = TRUE;      
              }
            }
          }
        }
      } else {
        _use_gating = FALSE;
        sprintf(ErrBuf, "Input file is NOT a listmode data file - gating is not available.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
      }
    }
    
    /* Setup hyper-resolution values */
    _crys_tx_adj = (_crys_tx_adj / _trans_pitch);
    _crys_ty_adj = (_crys_ty_adj / _axial_pitch);
    
    /* Insure a "valid" maximum ring difference for the given span */
    naxes_in = ((_max_rd + (_span / 2)) / _span) + 1;
    _max_rd = ((naxes_in - 1) * _span) + (_span / 2);
    /* Check to make sure that the maximum ring difference is "valid" */
    if (_max_rd >= _axial_crys) _max_rd = _axial_crys - 1;
    
    /* Check for SSRB and efficiency file output and set max ring diff */
    // DFN 07/21/04 Turned "off" for randoms estimation testing.
    if ((_bin_type == SSRB) && (eff_flg)) _max_rd = _pModel->max_ring_difference_SSRB;
    
    /* Now use any input values to get "true" overall parameters, if needed for ALL types */
    if (!Errflg) {
      /* Setup pointer to model */
      _plist_info->pModel = _pModel;
      sprintf(ErrBuf, " Processing with a span of %d and a maximum ring diff %d.", 
                       _span, _max_rd);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
    }
    
    /* Check for fan beam output - MUST be SinoData output */
    if (_fan_beam && !Errflg) {
      if (!(_output_mode == SinoData))  {
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, "Fan beam output requires output mode to be sinogram data.\n");
          fprintf(_log_ptr, "Continuing as standard sinogram data (fan beam output turned off).\n");
        }
        fprintf(stderr, "Fan beam output requires output mode to be sinogram data.\n");
        fprintf(stderr, "Continuing as standard sinogram data (fan beam output turned off).\n");
        _fan_beam = FALSE;
      } else {
        /* Default projections and angles are the number of crystals per ring */
        _study_projs = _crys_per_ring;
        _def_angles = _crys_per_ring;
      }
    }
    
    /* Now get the default sinogram size */
    sino_size = _def_angles * _study_projs;
    /* Check for remapping flag and prior remapping */
    if (_remap && pmain_hdr->arc_correction_applied && !Errflg) {
      if (_log_ptr != NULL) {
        fprintf(_log_ptr, "Remapping has already been performed on input data file.\n");
        fprintf(_log_ptr, "Continuing without remapping.\n");
      }
      fprintf(stderr, "Remapping has already been performed on input data file.\n");
      fprintf(stderr, "Continuing without remapping.\n");
      _remap = FALSE;
    } else if (_remap && !pmain_hdr->arc_correction_applied && !Errflg) {
      if (_verbose) fprintf(stdout, "Opening remapping data file.\n");
      /* Open remap data file */
      _remap_ptr = fopen(remap_file, "rt");     /* Assume a text file for now */
      if (_remap_ptr == NULL) {                 /* Check for problems */ 
        sprintf(ErrBuf, "Error opening remapping data file - %s.", 
                         remap_file);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
      /* Read the first line containing the number of remap projections, 
           angles, and crystal pitch */
      if ((TempStr = fgets(Str, STRLEN, _remap_ptr)) != NULL) {
        sscanf (Str, "%d %d %f", &_remap_projs, &_remap_angles, &_remap_crystal_pitch);
        if ((_remap_projs <= 0) || (_remap_angles <= 0) || (_remap_crystal_pitch <= 0.0)) {
          sprintf(ErrBuf, "Error in remapping sinogram size found in remapping data file - %s.", 
                           remap_file);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          Errflg = FAILURE;
        }
      } else {
        sprintf(ErrBuf, "Error reading remapping data file - %s.", remap_file);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;
      }
      /* Create remap data structures and read remapping data */
      if (!Errflg) {
        /* Get the remapped sinogram size */
        _remap_sino_size = _remap_angles * _remap_projs;
        /* Create the remapped sinogram */
        _remap_sino = (int *) malloc((unsigned int) _remap_sino_size * sizeof(int));
        if (_remap_sino == NULL) {
          sprintf(ErrBuf, " Memory allocation error for remapped sinogram: %ul bytes.", 
                  ((unsigned int) _remap_sino_size * sizeof(int)));
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          Errflg = FAILURE;     
        }
        /* Create the remapped float sinogram */
        if (!Errflg) {
          _remap_fsino = (float *) malloc((unsigned int) _remap_sino_size * sizeof(float));
          if (_remap_fsino == NULL) {
            sprintf(ErrBuf, " Memory allocation error for remapped float sinogram: %ul bytes.", 
                    ((unsigned int) _remap_sino_size * sizeof(float)));
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            Errflg = FAILURE;     
          }
        }
        /* Create the projection map sinogram */
        if (!Errflg) {
          _proj_map = (int *) malloc((unsigned int) sino_size * sizeof(int));
          if (_proj_map == NULL) {
            sprintf(ErrBuf, " Memory allocation error for projection map sinogram: %ul bytes.", 
                    ((unsigned int) sino_size * sizeof(int)));
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            Errflg = FAILURE;     
          }
        }
        /* Create the angle map sinogram */
        if (!Errflg) {
          _angle_map = (int *) malloc((unsigned int) sino_size * sizeof(int));
          if (_angle_map == NULL) {
            sprintf(ErrBuf, " Memory allocation error for angle map sinogram: %ul bytes.", 
                    ((unsigned int) sino_size * sizeof(int)));
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            Errflg = FAILURE;     
          }
        }
        /* Create the projection mapping fraction 0 sinogram */
        if (!Errflg) {
          _proj_frac0 = (float *) malloc((unsigned int) sino_size * sizeof(float));
          if (_proj_frac0 == NULL) {
            sprintf(ErrBuf, " Memory allocation error for projection mapping fraction 0 sinogram: %ul bytes.", 
                    ((unsigned int) sino_size * sizeof(float)));
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            Errflg = FAILURE;     
          }
        }
        /* Create the projection mapping fraction 1 sinogram */
        if (!Errflg) {
          _proj_frac1 = (float *) malloc((unsigned int) sino_size * sizeof(float));
          if (_proj_frac1 == NULL) {
            sprintf(ErrBuf, " Memory allocation error for projection mapping fraction 1 sinogram: %ul bytes.", 
                    ((unsigned int) sino_size * sizeof(float)));
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            Errflg = FAILURE;     
          }
        }
        /* Create the angle mapping fraction 0 sinogram */
        if (!Errflg) {
          _angle_frac0 = (float *) malloc((unsigned int) sino_size * sizeof(float));
          if (_angle_frac0 == NULL) {
            sprintf(ErrBuf, " Memory allocation error for angle mapping fraction 0 sinogram: %ul bytes.", 
                    ((unsigned int) sino_size * sizeof(float)));
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            Errflg = FAILURE;     
          }
        }
        /* Create the angle mapping fraction 1 sinogram */
        if (!Errflg) {
          _angle_frac1 = (float *) malloc((unsigned int) sino_size * sizeof(float));
          if (_angle_frac1 == NULL) {
            sprintf(ErrBuf, " Memory allocation error for angle mapping fraction 1 sinogram: %ul bytes.", 
                    ((unsigned int) sino_size * sizeof(float)));
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            Errflg = FAILURE;     
          }
        }
        
        /* Data structures created, now read the necessary data */
        if (!Errflg) {
          for (i = 0; i < sino_size; i++) {
            if ((TempStr = fgets(Str, STRLEN, _remap_ptr)) != NULL) {
              itmp = sscanf (Str, "%d %f %f %d %f %f", 
                                  &_proj_map[i], &_proj_frac0[i], &_proj_frac1[i], 
                                  &_angle_map[i], &_angle_frac0[i], &_angle_frac1[i]);
              if (itmp != 6) {
                sprintf(ErrBuf, "Error in remapping data found in remapping data file - %s.", 
                                 remap_file);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
                Errflg = FAILURE;
              }
            } else {
              sprintf(ErrBuf, "Error reading remapping data file - %s.", remap_file);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              Errflg = FAILURE;
            }
          }
          /*
          fptr = fopen("test.map", "wt");
          fprintf(fptr, " %d  %d  %d  %f\n", _remap_projs, _remap_angles, 
                                         _remap_sino_size, _remap_crystal_pitch);
          for (i = 0; i < sino_size; i++) {
            fprintf(fptr, " %d %f %f  %d %f %f\n", 
                            _proj_map[i], _proj_frac0[i], _proj_frac1[i], 
                            _angle_map[i], _angle_frac0[i], _angle_frac1[i]);
          }
          fclose(fptr);
          */
        }
      }
    } else if (!Errflg) {
      /* Just set the remap parameters to be the same as the "normal" sinograms */
      _remap_projs = _study_projs;
      _remap_angles = _def_angles;
      _remap_sino_size = _remap_angles * _remap_projs;
      _remap_crystal_pitch = pmain_hdr->transaxial_crystal_pitch;
    }
    
    /* Check half-life validity */
    if (half_life < MIN_HALF_LIFE) {
      _lambda = 0.0;                    /* "lambda" factor is "0.0" */
    } else {
      _lambda = (float) log(2.0F) / half_life;   /* Get "lambda" factor */
    }
    
    /* Get pointer to listmode (input) main header */
    if (!Errflg) {
      pmain_hdr = &_plist_info->main_hdr;
      /* Check for either gating flag OR gating info in listmode main header */
      if (_use_gating) {
        /* NOTE: Command line and/or command file gating info overrides header */
        pmain_hdr->gate_inputs = _gates;          /* Get number of gates */
        itmp = 0;
        /* Get each gate inputs information */
        for (i = 0; i < _available_gates; i++) {
          if (_gate_used[i]) {
            pmain_hdr->gate_used[i] = TRUE;               /* Indicate it's being used */
            pmain_hdr->gate_bins[i] = _gate_bins[i];   /* Number of bins per cycle */
            /* Store gate input range - in secs */
            pmain_hdr->gate_range_min[i] = (float) _gate_min_cycle[i] / 1000.0F;
            pmain_hdr->gate_range_max[i] = (float) _gate_max_cycle[i] / 1000.0F;
            /* Store gate description */
            strcpy(pmain_hdr->gate_description[i], _gate_descr[i]);
          }
        }
      } else if ((file_type == ListModeData) && (pmain_hdr->gate_inputs > 0)) {
        /* Listmode header has gate inputs defined. The assumption is that the "defined" 
             gate input corresponds to the same "physical" gate. */
        /* Clear initial gate bin value */
        itmp = 1;
        for (i = 0; i < _available_gates; i++) {
          /* Check to see if it's being used */
          if (pmain_hdr->gate_used[i]) {
            /* Get number of gate bins & range - in msecs */
            _gate_bins[i] = pmain_hdr->gate_bins[i];
            rtmp = pmain_hdr->gate_range_min[i] * 1000.0F;
            _gate_min_cycle[i] = (int) rtmp;
            rtmp = pmain_hdr->gate_range_max[i] * 1000.0F;
            _gate_max_cycle[i] = (int) rtmp;
            if (_gate_bins[i] <= 0) {
              Errflg = -1;
            } else {
              itmp *= _gate_bins[i];        /* Get bin multiplier */
              _gate_used[i] = TRUE;         /* Gate being used in study - by "gate" */
            }
          }
        }
        if (!Errflg) {
          /* Store total gating bins */
          _gating_bins = itmp;
          _use_gating = TRUE;
        }
      }
    }
    
    /* Open listmode file for gating input lookahead, if needed */
    if (_use_gating && !Errflg) {
      /* Check for each gate inputs */
      for (i = 0; i < _available_gates; i++) {
        /* Check a "valid" gate */
        if (_gate_used[i]) {
          /* Check for ONLY a running average */
          if ((_gate_min_cycle[i] >= 0) || (_gate_max_cycle[i] >= 0)) {
            /* Initialize access to listmode data file and info structure */
            _pgate_info[i] = Init_List_Mode(list_file, _model, ErrBuf);
            if (_pgate_info[i] == NULL) {
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              Errflg = FAILURE;
            }
          }
        }
      }
    }
    
    /* DFN 07/26/04  Check for non-511keV TX sources */
    if ((_lambda != 0.0) && iso_flg && (_isotope_parameters != NULL) && _tx_scatter_correct) {
      if (_isotope_parameters->photopeak_type != PhotoPeak_at_511) {
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, "Isotope is not 511keV emitter: %s.\n", _isotope_parameters->isotope);
          fprintf(_log_ptr, "Continuing without TX scatter correction.\n");
        }
        fprintf(stdout, "Isotope is not 511keV emitter: %s.\n", _isotope_parameters->isotope);
        fprintf(stdout, "Continuing without TX scatter correction.\n");
        _tx_scatter_correct = FALSE;
      }
    }
    
    /* Set the offset for the window */
    _tx_delay = ((_tx_delay / (float) _crys_per_ring) * (float) _steps_per_rev);
    _tx_delay_sq = _tx_delay * _tx_delay;
    
    /* Check deadtime correction versus acquistion mode - coincidence ONLY */
    if ((_deadtime_type != NoDeadTime) && (_acq_mode != ACQ_COIN) && !Errflg) {
      sprintf(ErrBuf, "Not in coincidence mode - disabling deadtime correction.");
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      //fprintf(stdout, "%s\n", ErrBuf);
      _deadtime_type = NoDeadTime;       /* Not coincidence mode, disable deadtime correction */
    }
    
    /* Open blank data file if needed */
    if ((_output_mode == AttnData) && !Errflg) {
      if (_verbose) fprintf(stdout, "Opening blank data file.\n");
      /* Initialize access to blank data file and info structure */
      _pblank_info = Init_Data_File(blank_file, READ_ONLY, ErrBuf);
      if (_pblank_info == NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;
      } 
    }
    
    /* Open output data file */
    if (!Errflg) {
      if (_verbose) fprintf(stdout, "Opening output data file.\n");
      /* Initialize access to output data file and info structure */
      /* Open data file - first frame - it's a "write" file */
      if ((_TX_sino_in || _norm_sino_in || _remap_sino_in) && 
          (_plist_info->main_hdr.total_frames > 1)) {
        _pout_info = Init_Data_File(out_file, WRITE_MULTI, ErrBuf);
      } else {
        /* Check for continuous bed motion */
        if (_horiz_cbm_flg) {
          _pout_info = Init_Data_File(out_file, READ_WRITE_NEW, ErrBuf);
        } else {
          _pout_info = Init_Data_File(out_file, write_out, ErrBuf);
        }
      }
      /* Check for any problems */
      if (_pout_info == NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;
      } else {
        /* Fill in main header */
        /* Copy the listmode main header to the output main header */
        ErrStr = Main_Hdr_Copy(&_plist_info->main_hdr, 
                               &_pout_info->main_hdr);
        if (ErrStr != NULL) {
          sprintf(ErrBuf, "Error copying listmode main header");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          Errflg = FAILURE;
        } else {  /* Now fill in the "different" ones and open it */
          /* Get pointer to output main header */
          pmain_hdr = &_pout_info->main_hdr;
          /* Name of the data file (with/no path) */
          strcpy(pmain_hdr->filename, out_file);
          pmain_hdr->file_type = _output_mode;    /* Data file type */
          /* Update version number of parameters - VERSION of hdr routines */
          pmain_hdr->version = hdr_version;
          pmain_hdr->total_frames = 0;            /* Number of frames */
          /* Radial field-of-view (cm) from (mm) */
          pmain_hdr->rFov = _rFov / 10.0F;
          /* Acquisition mode - store based on any "changes" */
          pmain_hdr->acquisition_mode = _acq_mode;
          /* Do some "specific" to file */          
          /* Data type and others... */
          switch (_output_mode) {
            case SinoData:
            default:
              /* Check for continuous bed motion */
              if (_horiz_cbm_flg) pmain_hdr->data_type = PROC_FLOAT;
              else pmain_hdr->data_type = PROC_INT;
              /* Check for dynamic acquisition */
              if (_dynflg) pmain_hdr->acquisition_mode = Dynamic_Acq;
              /* Check for deadtime correction being applied */
              if (_deadtime_type) pmain_hdr->deadtime_correction_applied = _deadtime_type;
              break;
            case NormData:
              // DFN 09/22/04  Added support for component generated blanks
              pmain_hdr->data_type = PROC_FLOAT;
              if (_acq_mode != ACQ_SINGLES) {
                /* Check for an input normalization type */
                if (norm_type_in != -1) _norm_type = norm_type_in;
/* For "special" situations, set default to "inversion, otherwise take the "default" */
#ifdef INV_NORM_DEFINED 
                else _norm_type = PLANE_NORM;         /* Set norm default - inversion */
#endif
                /* Check for cylinder or pt src */
                if (cyl_flg) {
                  if (_norm_type == COMP_NORM) {
                    pmain_hdr->normalization_applied = CylComponent;
                  } else {
                    pmain_hdr->normalization_applied = CylInversion;
                  }
                } else {
                  if (_norm_type == COMP_NORM) {
                    pmain_hdr->normalization_applied = PtSrcComponent;
                  } else {
                    pmain_hdr->normalization_applied = PtSrcInversion;
                  }
                }
              } else {
                /* It's not a "norm", but a blank, if it's singles mode */
                pmain_hdr->file_type = BlankData;
              }
              break;
            case AttnData:
              pmain_hdr->data_type = PROC_FLOAT;
              /* Check for pt source in TX coincidence or singles */
              if (_acq_mode == ACQ_WINTXCOIN) {
                pmain_hdr->attenuation_applied = PtSrcWinTxCoin;
              } else if (_acq_mode == ACQ_TXCOIN) {
                pmain_hdr->attenuation_applied = PtSrcTxCoin;
              } else {
                pmain_hdr->attenuation_applied = PtSrcTxSingles;
              }
              // DFN 08/16/04  Added support for "big" block smoothing
              if ((_nAxes == 1) && (_debug & DEBUG_OUTPUT_BIG_BLOCK)) {
                /* Change the axial/transaxial pitch and x/y/z/dims */
                pmain_hdr->axial_plane_size *= 2.0F;
                pmain_hdr->transaxial_bin_size *= 2.0F;
                pmain_hdr->x_dim /= 2;
                pmain_hdr->y_dim /= 2;
                pmain_hdr->z_dim = ((pmain_hdr->z_dim + 1) / 2);
              }
              /* Check for scatter correction being applied */
              if (_tx_scatter_correct) {
                /* Check for acquisition mode */
                if (_acq_mode == ACQ_WINTXCOIN) {
                  pmain_hdr->scatter_correction = TXWindCoinSub;
                } else {
                  pmain_hdr->scatter_correction = TXSinglesModel;
                }
              }
              /* Check for deadtime correction being applied */
              if (_deadtime_type) pmain_hdr->deadtime_correction_applied = _deadtime_type;
              /* Name of the blank file (with/no path) */
              strcpy(pmain_hdr->blank_filename, blank_file);
              // DFN 09/20/04  Added support for non-511keV sources and input values
              if ((_non_511keV_scaling) && (_non_511keV_scaling_factor == 1.0F) && 
                  (_isotope_parameters != NULL)) {
                _non_511keV_scaling_factor = _Photo_Peak_Attn_Scaling[_isotope_parameters->photopeak_type];
              }
              break;
          }
          /* Check for dynamic framing */
          if (_dynflg && _horiz_cbm_flg) {
            /* Specify multi-frame output */
            _pout_info->hdr_file.multi_write = TRUE;
          }
          /* Data order  - default is "sinogram"*/
          pmain_hdr->data_order = ElVwAxRd;
          /* Span of data */
          pmain_hdr->span = _span;                   
          /* Ring difference of data */
          pmain_hdr->ring_difference = _max_rd;               
          /* Histogram program version number */
          pmain_hdr->histogram_version = (float) VERSION;              
          /* Rebinning type */
          pmain_hdr->rebinning_type = _bin_type;              
          /* Rebinning program version number */
          pmain_hdr->rebinning_version = (float) VERSION;
          /* Check for decay correction being applied */
          if (_lambda != 0.0F) {
            /* Put decay correction in during histogramming (list_hist) */
            /* Decay correction applied */
            pmain_hdr->decay_correction_applied = TRUE;
            /* Get "global" correction back to dose measurement */
            /* Get injection time */
            ErrStr = Date_strtotime_t(pmain_hdr->injection_time, 
                                        &injection_tm);
            if (ErrStr != NULL) {
              /* Set "global" correction to "1.0" */
              pmain_hdr->injection_decay_correction = 1.0F;
              /* No need for message, continue histogramming
              fprintf(stderr, "%s\n", ErrStr);
              fprintf(stderr, "Continuing with histogramming.\n");
              */
            } else {
              /* Get scan start time */
              ErrStr = Date_strtotime_t(pmain_hdr->scan_time, &scan_tm);
              if (ErrStr != NULL) {
                /* Set "global" correction to "1.0" */
                pmain_hdr->injection_decay_correction = 1.0F;
                /* No need for message, continue histogramming
                fprintf(stderr, "%s\n", ErrStr);
                fprintf(stderr, "Continuing with histogramming.\n");
                */
              } else {
                /* Assumes that scan start was AFTER injection */
                del_t = difftime(scan_tm, injection_tm);
                /* Calculate "global" correction back to injection time */
                pmain_hdr->injection_decay_correction = (float) exp(_lambda * del_t);
              }
            }
          } else {
            pmain_hdr->decay_correction_applied = FALSE;
            /* Set "global" correction to "1.0" */
            pmain_hdr->injection_decay_correction = 1.0F;
          }
          /* Check for remapping */
          if (_remap) {
            /* Change output headers to reflect remapped values */
            pmain_hdr->default_projections = _remap_projs;
            pmain_hdr->default_transaxial_angles = _remap_angles;
            pmain_hdr->transaxial_crystal_pitch = _remap_crystal_pitch;
            pmain_hdr->data_type = PROC_FLOAT;
            pmain_hdr->x_dim = _remap_projs;
            pmain_hdr->y_dim = _remap_angles;
            /* Set the arc correction flag since the remap is a "flat" projection */
            pmain_hdr->arc_correction_applied = TRUE;
            
            /* Everything is "ok", fill in sub header */
            /* Get pointer to output sub header */
            psub_hdr = &_pout_info->sub_hdr;
            /* NOTE: ONLY fill in those that are "current" */
            /* Frame number */
            psub_hdr->frame = _frame;                  
            /* Prompts, delays, trues */
            psub_hdr->event_type = _event_type;             
            /* Gate number */
            psub_hdr->gate = _gate;                   
            /* Bed number */
            psub_hdr->bed = _bed;                    
            /* Bed offset (cm) */
            psub_hdr->bed_offset = _bed_offset;  
          }
        }
      } 
    }
    
    /* Get pointer to current model block numbering */
    if (!Errflg) {
      /* Setup pointer to model */
      _pout_info->pModel = _pModel;
      _pBlock_Numbers = Get_Block_Numbering(_model);
      if (_pBlock_Numbers == NULL) {
        sprintf(ErrBuf, " No block numbering available for model %d.", _model);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;
      }
    }
    
    /* Now open any of the "extra" output files */ 
    
    /* Check for normalization */
    if ((_output_mode == NormData) && !Errflg) {
    
      /* Open blank data file if needed */
      if (blankflg && ((_acq_mode != ACQ_COIN) || backflg)) {
        /* Initialize access to blank data file and info structure */
        _pblank_info = Init_Data_File(blank_file, write_out, ErrBuf);
        if (_pblank_info == NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          Errflg = FAILURE;
        } else {
        
          /* Copy main from "output" headers */
          ErrStr = Main_Hdr_Copy(&_pout_info->main_hdr, 
                                 &_pblank_info->main_hdr);
          /* Check for errors */ 
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            Errflg = FAILURE;
          } else {
            /* Data file type */       
            _pblank_info->main_hdr.file_type = BlankData;
            /* Acquisition mode - store based on any "changes" */
            _pblank_info->main_hdr.acquisition_mode = _acq_mode;
            /* Name of the blank file (with/no path) */
            strcpy(_pblank_info->main_hdr.filename, blank_file);
            /* Check for deadtime correction being applied */
            if (_deadtime_type) _pblank_info->main_hdr.deadtime_correction_applied = _deadtime_type;
            /* Copy subheader from "output" headers */      
            ErrStr = Sub_Hdr_Copy(&_pout_info->sub_hdr, 
                                  &_pblank_info->sub_hdr);
            /* Check for errors */ 
            if (ErrStr != NULL) {
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
              fprintf(stderr, "%s\n", ErrStr);
              Errflg = FAILURE;
            } 
            /* Check for remapping and set blank data type */
            if (_remap || (_norm_type == COMP_NORM)) {
              _pblank_info->main_hdr.data_type = PROC_FLOAT;
            } else {
              _pblank_info->main_hdr.data_type = PROC_INT;
            }
          }
        }
      }
      
      /* If needed, open crystal interference file */
      if (crys_flg && !Errflg) {
        _crys_ptr = fopen(crys_file, "wb");   /* Always create a new file */
        if (_crys_ptr == NULL) {               /* Check for problems */
          sprintf(ErrBuf, "Error opening crystal interference file - %s.", crys_file);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          Errflg = FAILURE;        
        }
      }
    
      /* Check for cylinder normalization */
      if (cyl_flg) {
        _cyl_norm = TRUE;
        _ptsrc_radius = cyl_rad;              /* Get cylinder radius */
      }
    }
    
    /* Check for output TX scatter correction file */
    if (_tx_scatter_file && !Errflg) {
      /* Initialize access to TX scatter correction data file and info structure */
      _pscat_info = Init_Data_File(scat_file, write_out, ErrBuf);
      if (_pscat_info == NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;
      } else {
        /* Copy main from "output" headers */
        ErrStr = Main_Hdr_Copy(&_pout_info->main_hdr, 
                               &_pscat_info->main_hdr);
        /* Check for errors */ 
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          Errflg = FAILURE;
        } else {
          /* Data file type */       
          _pscat_info->main_hdr.file_type = SinoData;
          /* Check for deadtime correction being applied */
          _pscat_info->main_hdr.deadtime_correction_applied = NoDeadTime;
          /* Copy subheader from "output" headers */      
          ErrStr = Sub_Hdr_Copy(&_pout_info->sub_hdr, 
                                &_pscat_info->sub_hdr);
          /* Check for errors */ 
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            Errflg = FAILURE;
          }
          /* Set scatter data type */        
          _pscat_info->main_hdr.data_type = PROC_FLOAT;
        }
      }
      
    }
    
    /* If needed, open crystal efficiency file, DON'T if Blank sinogram input for norm */
    if (eff_flg && !_norm_sino_in && !Errflg) {
      _eff_ptr = fopen(eff_file, "wb");     /* Always create a new file */
      if (_eff_ptr == NULL) {                /* Check for problems */
        sprintf(ErrBuf, "Error opening crystal efficiency file - %s.", eff_file);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
    }
    /* If needed, open geometric profile file */
    if (geom_flg && !Errflg) {
      _geom_ptr = fopen(geom_file, "wb");     /* Always create a new file */
      if (_geom_ptr == NULL) {                /* Check for problems */
        sprintf(ErrBuf, "Error opening geometric profile file - %s.", geom_file);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
    }
    /* If needed, open geometric profile file */
    if (plane_profile_flg && !Errflg) {
      /* Always create a new file */
      _plane_profile_ptr = fopen(plane_profile_file, "wb");
      if (_plane_profile_ptr == NULL) {         /* Check for problems */
        sprintf(ErrBuf, "Error opening plane profile file - %s.", plane_profile_file);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
    }
    
    /* If needed, open TX source position files DEBUG_PTSRC_BIN */
    if ((_acq_mode != ACQ_COIN) && (_debug & DEBUG_PTSRC_BIN) && !Errflg) {
      /* Open binary TX source position file */
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, bin_txsrc_file);
      sprintf(ErrBuf, "Opening binary TX source position file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      _bin_txsrc_ptr = fopen(str0, "wb"); /* Always create a new file */
      if (_bin_txsrc_ptr == NULL) {                /* Check for problems */ 
        sprintf(ErrBuf, "Error opening binary TX source position file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
      /* Open binary calculated TX source position file */
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, bin_txcalc_file);
      sprintf(ErrBuf, "Opening binary calculated TX source position file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      _bin_txcalc_ptr = fopen(str0, "wb"); /* Always create a new file */
      if (_bin_txcalc_ptr == NULL) {                /* Check for problems */
        sprintf(ErrBuf, "Error opening binary calculated TX source position file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
      /* Open binary off detectors file */
      if (_local) strcpy(str0, _ldrive);
      else strcpy(str0, _rdrive);
      strcat(str0, _test_dir);
      strcat(str0, bin_offdet_file);
      sprintf(ErrBuf, "Opening binary off detectors file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      _bin_offdet_ptr = fopen(str0, "wb"); /* Always create a new file */
      if (_bin_offdet_ptr == NULL) {                /* Check for problems */ 
        sprintf(ErrBuf, "Error opening binary off detectors file - %s.", str0);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
    }
    /* If needed, open TX source position file */
    if ((_acq_mode != ACQ_COIN) && txsrc_flg && !Errflg) {
      sprintf(ErrBuf, "Opening TX source position file - %s.", txsrc_file);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      _txsrc_ptr = fopen(txsrc_file, "wt"); /* Always create a new file */
      if (_txsrc_ptr == NULL) {                /* Check for problems */ 
        sprintf(ErrBuf, "Error opening TX source position file - %s.", txsrc_file);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
      fprintf(_txsrc_ptr, "# TX src position data.\n");
      fprintf(_txsrc_ptr, "#\n#  Pre-scan start data:\n");
      fprintf(_txsrc_ptr, "#  -1  _cur_time  cur_axial   cur_rot\n");
      fprintf(_txsrc_ptr, "#\n#  During scan data:\n");
      fprintf(_txsrc_ptr, "#  _cur_time  cur_axial  cur_rot  _tx_head  ");
      fprintf(_txsrc_ptr, "_tx_ax  _tx_ay\n#\n");
    }
    /* If needed, open horizontal bed position file */
    if (horiz_bed_flg && !Errflg) {
      sprintf(ErrBuf, "Opening horizontal bed position file - %s.", horiz_bed_file);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      /* Always create a new file */      
      _horiz_bed_ptr = fopen(horiz_bed_file, "wt");
      if (_horiz_bed_ptr == NULL) {                /* Check for problems */
        sprintf(ErrBuf, "Error opening horizontal bed position file - %s.", horiz_bed_file); 
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
      fprintf(_horiz_bed_ptr, "# Horizontal bed position data.\n");
      fprintf(_horiz_bed_ptr, "#\n#  _cur_time  _horiz_bed_pos  encoder_value\n#\n");
    }
    /* If needed, open vertical bed position file */
    if (vert_bed_flg && !Errflg) {
      sprintf(ErrBuf, "Opening vertical bed position file - %s.", vert_bed_file);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      /* Always create a new file */      
      _vert_bed_ptr = fopen(vert_bed_file, "wt");
      if (_vert_bed_ptr == NULL) {                /* Check for problems */
        sprintf(ErrBuf, "Error opening vertical bed position file - %s.", vert_bed_file);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
      fprintf(_vert_bed_ptr, "# Vertical bed position data.\n");
      fprintf(_vert_bed_ptr, "#\n#  _cur_time  _vert_bed_pos  encoder_value\n#\n");
    }
    /* If needed, open TX bucket histogram file, TX verify */
    if ((_acq_mode == ACQ_SINGLES) && bucket_flg && !Errflg) {
      sprintf(ErrBuf, "Opening TX bucket histogram file - %s.", bucket_file);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      _bucket_ptr = fopen(bucket_file, "wb"); /* Always create a new file */
      if (_bucket_ptr == NULL) {                /* Check for problems */ 
        sprintf(ErrBuf, "Error opening TX bucket histogram file - %s.", bucket_file);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      }
    }
    
    
    /* For certain "debugs", open debug file */
    if (((_debug & DEBUG_TIME) || (_debug & DEBUG_SINGLES_PROB)) && !Errflg) {
      if (_local) {
          strcpy(str0, debug_file);
      } else {
          strcpy(str0, _base_output_filename);
          strcat(str0, "_");
          strcat(str0, debug_file);
      }
      sprintf(ErrBuf, "Opening debug text file - %s.", str0);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stdout, "%s\n", ErrBuf);
      _debug_ptr = fopen(str0, "wt"); /* Always create a new file */
      if (_debug_ptr == NULL) {                /* Check for problems */
        sprintf(ErrBuf, "Error opening debug file - %s.", str0); 
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        Errflg = FAILURE;        
      } 
    }
    
    /* Initialize the PET "study" information */
    if (!Errflg) {
      // DFN 02/24/05 Added support for PET "study" information
      _pStudy->pModel = _pModel;                    /* Pointer to the current model */
      _pStudy->projections = _study_projs;            /* Number of transaxial projections in study */
      _pStudy->transaxial_angles = _def_angles;     /* Number of transaxial angles in study */
      _pStudy->Z_Span = _span;                      /* Span of study */
      _pStudy->ring_diff = _max_rd;                 /* Max ring difference of study */
      
      _pStudy->lld = _plist_info->main_hdr.lld;     /* Lower energy threshold of study */
      _pStudy->uld = _plist_info->main_hdr.uld;     /* Upper energy threshold of study */
      _pStudy->rFov = _plist_info->main_hdr.rFov;   /* Radial Field of View of study */
      
      /* Set the Z elements via "Calc_Z_Elements" */
      Errflg = Calc_Z_Elements(_axial_crys, _bin_type, _span, _max_rd, 
                               &_nAxes, &_tot_Z, &_pStudy->z_elements[0]);
      if (!Errflg) {
        /* Max number of 2D planes in study */
        _max_Z = _pStudy->z_elements[0];
        _pStudy->max_Z = _max_Z;
        _pStudy->nAxes = _nAxes;                    /* Number of axes in study */
      }
    }
    // DFN 05/14/04 Added support for "unusual" values for sinogram inputs */
    if (!Errflg) {
      if (file_type != ListModeData) {
        _max_Z = _plist_info->main_hdr.z_dim;
        _tot_Z = _max_Z;
        _pStudy->max_Z = _max_Z;                  /* Max number of 2D planes in study */
        /* Number of W dimension elements - axes */
        _nAxes = _plist_info->main_hdr.w_dim; 
        _pStudy->nAxes = _nAxes;
        if (_nAxes > 1) {                      /* Add in the planes/axis */
          for (i = 1; i < _nAxes; i++) {
            /* Number of Z elements per segment */
            _tot_Z += _plist_info->main_hdr.delta_elements[i];
            _pStudy->z_elements[i] = _plist_info->main_hdr.delta_elements[i] / 2;
          }
        }
      } 
    }
      
    /* Initialize the histogram data structure */
    if (!Errflg) {
      Errflg = init_hist_data(&_hist_data);
      if (Errflg) {
        sprintf(ErrBuf, "Error initializing histogram data structure to NULL.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
      }
    }
    
    /* Check for singles attenuation correction and "bump" smoothing iterations */
    if (!Errflg) {
      if ((_output_mode == AttnData) && (_acq_mode == ACQ_SINGLES) && (_bed_motion != Cont_Bed_Motion)) {
        _Smooth_Iters += DEF_SINGLES_ATTN_SMOOTH;
      }
    }
    
    /* Create the arrays inside the histogram data structure */
    if (!Errflg) {
      Errflg = create_hist_data(&_hist_data);
      if (Errflg) {
        sprintf(ErrBuf, "Error creating arrays in histogram data structure.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
      }
    }
    
    // DFN 08/31/04  Added support for default base normalization and blanks directory
    strcpy(_base_norm_dir, _base_data_directory);
    strcat(_base_norm_dir, _def_norm_dir);
    strcpy(_base_blank_dir, _base_data_directory);
    strcat(_base_blank_dir, _def_blank_dir);
    
    // DFN 03/16/04 Added support for possible use of geometric normalizations
    /* Get pointer to current model's default geometric correction factors */
    _pComp_Norm = Get_Component_Norm(_model);
    /* Check for valid default geometric correction factors */
    if (_pComp_Norm == NULL) {
      sprintf(ErrBuf, "No valid default geometric correction factors for model %s.", 
                      _pModel->model_name);
      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
      fprintf(stderr, "%s\n", ErrBuf);
    }
    // DFN 11/05/03 Added support for geometric normalization of cont. bed motion
    if ((_output_mode == SinoData) && _horiz_cbm_flg && _cbm_geo_norm && !Errflg) {
      /* Check for valid default geometric correction factors */
      if (_pComp_Norm == NULL) {
        /* Get pointer to "empty" component set */
        _pComp_Norm = Get_Component_Norm(0);
        /* Check for valid space */
        if (_pComp_Norm == NULL) {
          sprintf(ErrBuf, "Continuing processing without geometric normalization.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          /* Turn off normalization */
          _cbm_geo_norm = FALSE;
        }
      }
      if (_cbm_geo_norm) {
        /* Check for default geometric correction factors for current system */
        /* Read in geometric correction file */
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
        } else {
          /* Count for geometric profile */
          itmp = _pModel->default_projections;
          sprintf(ErrBuf, "Reading geometric profile data - %s.", str0);
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          rtn_cnt = fread((char *) &_pComp_Norm->geometric[0], sizeof(float), 
                           itmp, fptr);
          if (rtn_cnt <= 0) {
            sprintf(ErrBuf, "Error reading geometric profile file - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
            /* Flag an error */
            Errflg = FAILURE;
          }
          fclose(fptr);
        }
      
        /* Read in crystal interference pattern */
        if (!Errflg) {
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
          } else {
            /* Count for crystal interference arrays */
            itmp = _pModel->default_projections * _pModel->transaxial_crystals_per_block;
            sprintf(ErrBuf, "Reading crystal interference data - %s.", str0);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s\n", ErrBuf);
            rtn_cnt = fread((char *) &_pComp_Norm->crystal_interference[0], sizeof(float), 
                             itmp, fptr);
            if (rtn_cnt <= 0) {
              sprintf(ErrBuf, "Error reading crystal interference file - %s.", str0);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              /* Flag an error */
              Errflg = FAILURE;
            }
            fclose(fptr);
          }
        }
        if (!Errflg) {
          /* Generate default geometric normalization sinogram */
          fsino = _hist_data.fsino;
          for (i = 0; i < _def_angles; i++) {
            /* Get crystal interference offset */
            cur_view = (i % _pModel->transaxial_crystals_per_block) * 
                         _pModel->default_projections;
            /* Get projection offset */
            cur_proj = (_pModel->default_projections - _study_projs) / 2;
            for (j = 0; j < _study_projs; j++) {
              rtmp = _pComp_Norm->geometric[cur_proj + j] * 
                          _pComp_Norm->crystal_interference[cur_view + cur_proj + j];
              /* Check for "valid" norm */
              if (rtmp > MIN_NORM) fsino[(i * _study_projs) + j] = 1.0F / rtmp;
              else fsino[(i * _study_projs) + j] = _out_of_bounds_norm;
            }
          }
          /* Set the normalization flag in the main header and a "string" for the filename */
          _pout_info->main_hdr.normalization_applied = PtSrcComponent;
          strcpy(_pout_info->main_hdr.norm_filename, "Default Geometric Components");
        }
      }
    }
    
    // DFN 03/01/05  Added support for attn consistency processing 
    /* Check for attn output and consistency processing */
    if (!Errflg) {
      if ((_output_mode == AttnData) && (_attn_consist_flg)) {
        /* Create mapping for the consistency processing */
        _pconsist_map = Create_Study_Fourier_Rebin_Map(_pStudy, FALSE, ErrBuf);
        /* Check for errors */
        if (_pconsist_map == NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stderr, "%s\n", ErrBuf);
          Errflg = FAILURE;
        } else {
          /* Fill the mapping structure for the "direct" axis - it's all we need. */
          Generate_Fourier_Rebin_Map(_pStudy, _pconsist_map, 0);
        }
      } else _attn_consist_flg = FALSE;         /* Just to be sure */
    }
    
    /* Everything is setup, begin histogramming */
    if (!Errflg) {
      if (_verbose) fprintf(stdout, "Beginning histogramming.\n");
      
      if (_TX_sino_in || _norm_sino_in || _remap_sino_in) {
        if (_norm_sino_in) {
          /* If needed, open crystal efficiency file FOR READING */
          if (eff_flg && !Errflg) {
            if (_verbose) fprintf(stdout, "Opening crystal efficiency file.\n");
            fptr = fopen(eff_file, "rb");     /* Assume old file */
            if (fptr == NULL) {                /* Check for problems */
              sprintf(ErrBuf, "Error opening crystal efficiency file - %s.", eff_file);
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
              Errflg = FAILURE;
            } else {
              /* Read the efficiency data */
              if (_verbose) fprintf(stdout, "Reading crystal efficiency histogram.\n");   
              for (i = 0; i < _axial_crys; i++) {
                /* Read each ring */
                fread(&_hist_data.crys_hist[i * _crys_per_ring], sizeof(int), 
                       _crys_per_ring, fptr);
              }
              if (_verbose) fprintf(stdout, "Closing crystal efficiency file.\n");
              fclose(fptr);
            }
          }
        }
        /* Read all frames from the input sinogram for processing */
        while (!Errflg) {
          /* Get the "current" frame values to work on */
          _input_frame = _plist_info->sub_hdr.frame;
          _input_event = _plist_info->sub_hdr.event_type;
          _input_gate = _plist_info->sub_hdr.gate;
          _input_bed = _plist_info->sub_hdr.bed;
          if (_TX_sino_in) {
            /* "Reset" the blank to the beginning, no matter what we're doing */
            ErrStr = Data_Reset(_pblank_info);
            /* Check for errors */ 
            if (ErrStr != NULL) {
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
              fprintf(stderr, "%s\n", ErrStr);
              Errflg = FAILURE;
            } else {
              /* Generate and output the attenuation correction */
              if (_nAxes == 1) {
                Errflg = single_sino_attn(&_hist_data, _pout_info);
              } else {
                Errflg = sino_attn(&_hist_data, _pout_info);
              }
              if (Errflg) {
                sprintf(ErrBuf, "Error during attenuation calculation.");
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              }
            }
          } else if (_norm_sino_in) {
            // DFN 09/22/04  Added support for component generated singles blanks
            if (_acq_mode == ACQ_SINGLES) {
              Errflg = output_comp_blank(&_hist_data, _pout_info);
              if (Errflg) {
                sprintf(ErrBuf, "Error during component blank calculation.");
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              }
            } else {
              if ((!_cyl_norm) && (_norm_type == COMP_NORM)) {
                Errflg = output_comp_norm(&_hist_data, _pout_info);
                if (Errflg) {
                  sprintf(ErrBuf, "Error during normalization calculation.");
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                }
              } else if (_cyl_norm && (_norm_type == COMP_NORM)) {
                /* Generate and output the normalization */
                Errflg = output_cyl_comp_norm(&_hist_data, _pout_info);
                //Errflg = output_norm_inv(&_hist_data, _pout_info);
                if (Errflg) {
                  sprintf(ErrBuf, "Error during normalization calculation.");
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                }
              } else if (!_cyl_norm && (_norm_type == COMP_NORM)) {
                /* Generate and output the normalization */
                Errflg = output_comp_norm(&_hist_data, _pout_info);
                //Errflg = output_norm_inv(&_hist_data, _pout_info);
                if (Errflg) {
                  sprintf(ErrBuf, "Error during normalization calculation.");
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                }
              } else {
                /* Generate and output the normalization */
                //Errflg = output_norm(&_hist_data, _pout_info);
                Errflg = output_norm_inv(&_hist_data, _pout_info);
                if (Errflg) {
                  sprintf(ErrBuf, "Error during normalization calculation.");
                  if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                  fprintf(stderr, "%s\n", ErrBuf);
                }
              }
            }
          } else {
            /* Generate and output the attenuation correction */
            Errflg = remap_frame(&_hist_data, _pout_info);
            if (Errflg) {
              sprintf(ErrBuf, "Error during sinogram remapping.");
              if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
              fprintf(stderr, "%s\n", ErrBuf);
            }
          }
          ErrStr = Find_Next_Frame(_plist_info);
          if (ErrStr != NULL) {   /* Check for problems, treat as EOF... */
            //fprintf(stderr, "%s\n", ErrStr);
            Errflg = FAILURE;  
          }
        }
      } else if ((_output_mode == NormData) && (!_cyl_norm) && (_norm_type == COMP_NORM)) {
        /* Make sure listmode file is at beginning */
        ErrStr = Reset_List_Mode(_plist_info);
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          Errflg = FAILURE;
        } else {
          /* Set listmode buffer reset */
          _listbuf_reset = TRUE;
          // DFN 08/31/04  Changed to always do a "normal" histogramming before processing (check it)
          /* Check for 3D or SSRB, choose wisely */
          //if (_bin_type == SSRB) {
          //  Errflg = list_hist(&_hist_data);
          //} else {
          //  Errflg = output_comp_norm(&_hist_data, _pout_info);
          //}
          Errflg = list_hist(&_hist_data,prompt_Boot_Coeff,delay_Boot_Coeff);
          if (Errflg) {
            sprintf(ErrBuf, "Error during histogramming.");
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stderr, "%s\n", ErrBuf);
          }
          /* Check to see if singles were present */
          if (_singles_present) {
            /* Set parameters in main and subheader, just to be sure... */
            _pout_info->main_hdr.number_of_singles = _tot_blks;
            _pout_info->sub_hdr.number_of_singles = _tot_blks;
            /* Check for a "blank" file */
            if (_pblank_info != NULL) {
              _pblank_info->main_hdr.number_of_singles = _tot_blks;
              _pblank_info->sub_hdr.number_of_singles = _tot_blks;
            }
          }
          if (_rollcnt > 0) {
            sprintf(ErrBuf, "Time tag rollovers: %d.", _rollcnt);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s\n", ErrBuf);
          }
        }
      } else {
        /* Check for cont. bed motion */
        if (_horiz_cbm_flg) {
          /* Output a message */
          sprintf(ErrBuf, "  Searching listmode data file for min/max horizontal bed position.");
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
          fprintf(stdout, "%s\n", ErrBuf);
          /* Make sure listmode file is at beginning */
          ErrStr = Reset_List_Mode(_plist_info);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            Errflg = FAILURE;
          } else {
            Errflg = get_min_max_horiz_pos(_plist_info, 
                                           &_min_list_horiz_bed_pos, &_max_list_horiz_bed_pos);
          }
        }
        /* DO for ALL gates */
        while ((_output_gating_bin < _gating_bins) && !Errflg) {
          /* Output a message */
          if (_use_gating) {
            sprintf(ErrBuf, "  Processing gate %d.", _output_gating_bin);
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
            fprintf(stdout, "%s\n", ErrBuf);
          }
          /* Make sure listmode file is at beginning */
          ErrStr = Reset_List_Mode(_plist_info);
          if (ErrStr != NULL) {
            if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
            fprintf(stderr, "%s\n", ErrStr);
            Errflg = FAILURE;
          } else {
            /* If atten output, "reset" the blank to the beginning, no matter what we're doing */
            if (_output_mode == AttnData) {
              ErrStr = Data_Reset(_pblank_info);
              /* Check for errors */ 
              if (ErrStr != NULL) {
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
                fprintf(stderr, "%s\n", ErrStr);
                Errflg = FAILURE;
              }
            }
            /* Check for errors */
            if (!Errflg) {
              /* Check to see if gating listmode needs to be reset */
              if (_use_gating) {
                /* Check for each gate inputs */
                for (i = 0; i < _available_gates; i++) {
                  /* Check a "valid" gate */
                  if (_gate_used[i] && (_pgate_info[i] != NULL)) {
                    /* Output a message */
                    sprintf(ErrBuf, "  Resetting gating lookahead listmode file for gate %d.", i);
                    if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                    fprintf(stdout, "%s\n", ErrBuf);
                    /* Reset access to listmode data file and info structure for gating lookahead */
                    ErrStr = Reset_List_Mode(_pgate_info[i]);
                    if (ErrStr != NULL) {
                      if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
                      fprintf(stderr, "%s\n", ErrStr);
                      Errflg = FAILURE;
                    }
                  }
                }
              }
              /* Set listmode buffer reset */
              _listbuf_reset = TRUE;
              /* Check for cont. bed motion */
              if (_horiz_cbm_flg) {
                /* Update data file pointer to beginning of "frame" */
                Update_Data_Pointer(_pout_info);
              }
              /* Reset frame count and dynamic, if necessary, for gating */
              _frame_count = 0;
              /* Check for dynamic frames */
              if (_dynflg) {
                /* Clear dynamic frame increment and currrent dynamic */
                _dyn_inc = 0L;
                _dyncnt = 0;
                _frame_incs.current = 0;
                get_dynamic_incs(&_frame_incs);
              }
		
              Errflg = list_hist(&_hist_data, prompt_Boot_Coeff, delay_Boot_Coeff);
              if (Errflg) {
                sprintf(ErrBuf, "Error during histogramming.");
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stderr, "%s\n", ErrBuf);
              }
              /* Check to see if singles were present */
              if (_singles_present) {
                /* Set parameters in main and subheader, just to be sure... */
                _pout_info->main_hdr.number_of_singles = _tot_blks;
                _pout_info->sub_hdr.number_of_singles = _tot_blks;
                /* Check for a "blank" file */
                if (_pblank_info != NULL) {
                  _pblank_info->main_hdr.number_of_singles = _tot_blks;
                  _pblank_info->sub_hdr.number_of_singles = _tot_blks;
                }
              }
              if (_rollcnt > 0) {
                sprintf(ErrBuf, "Time tag rollovers: %d.", _rollcnt);
                if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
                fprintf(stdout, "%s\n", ErrBuf);
              }
              /* Increment output gate */
              _output_gating_bin++;
            }
          }     
        }
      }
    }
    /* Check for debug output */
    if ((_debug & DEBUG_PTSRC_CALIB) && !Errflg) {
      /* Open the file by just doing a write with "w+b" */
      fptr = fopen("ptsrcZ_cal.dat", "wb");     /* Open the file */
      if (fptr == NULL) {                   /* A "real" problem now */
        sprintf(ErrBuf, "Error opening ptsrc Z calibration histogram - ptsrcZ_cal.dat.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        return(FAILURE); 
      }
      rtn_cnt = fwrite((char *) _pt_src_Z_calib, sizeof(int), (_max_Z * _axial_crys), fptr);
      if (rtn_cnt != (_max_Z * _axial_crys)) {       /* A "real" problem now */
        sprintf(ErrBuf, "Error writing ptsrc Z calibration histogram - ptsrcZ_cal.dat.");
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stderr, "%s\n", ErrBuf);
        fclose(fptr);
        return(FAILURE); 
      }
      fclose(fptr);
    }
    if (_verbose && !Errflg) fprintf(stdout, "Histogramming completed.\n");
    /* Output some useful information EVERY time */
    if (!_TX_sino_in && !_norm_sino_in && !Errflg) {
      if (_acq_mode != ACQ_SINGLES) {
        if (_log_ptr != NULL) {
          fprintf(_log_ptr, "Minimum X crystal: %d    Maximum X crystal: %d.\n", 
                          _min_x_crys, _max_x_crys);
          fprintf(_log_ptr, "Minimum Y crystal: %d    Maximum Y crystal: %d.\n", 
                          _min_y_crys, _max_y_crys);
        }
        fprintf(stdout, "Minimum X crystal: %d    Maximum X crystal: %d.\n", 
                        _min_x_crys, _max_x_crys);
        fprintf(stdout, "Minimum Y crystal: %d    Maximum Y crystal: %d.\n", 
                        _min_y_crys, _max_y_crys);
      }
      if (_reported_raw_singles_counter > 0) {
        sprintf(ErrBuf, "Time marks: %I64d    Reported singles: %ld    Reported raw singles (CFDs): %ld.", 
                        _time_counter, _reported_singles_counter, _reported_raw_singles_counter);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
      } else {
        sprintf(ErrBuf, "Time marks: %I64d    Reported singles: %ld.", 
                        _time_counter, _reported_singles_counter);
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrBuf);
        fprintf(stdout, "%s\n", ErrBuf);
      }
      if (_log_ptr != NULL) {
        fprintf(_log_ptr, "  First time mark: %ld    last time mark: %ld.\n", 
                        _first_time_mark, _last_time_mark);
        fprintf(_log_ptr, "Point source positions: %ld   Axial position errors: %d.\n", 
                        _ptsrc_cnt, _axial_errcnt);
        /* Check for listmode data */
        if (file_type == ListModeData) {
          fprintf(_log_ptr, "  Optical count: %d   extras: %d.\n", 
                          _optical_cnt, _extra_optical);
          fprintf(_log_ptr, "Minimum encoder-calculated position difference: %d   at time %d.\n", 
                          _min_enc_diff, _min_enc_diff_time);
          fprintf(_log_ptr, "   Maximum encoder-calculated position difference: %d   at time %d.\n", 
                          _max_enc_diff, _max_enc_diff_time);
          /* Make sure that there's at least "1" */
          if (_enc_counter > 1L) {
            /* Calculate average and standard deviation */
            savg = (float) _tot_enc_diff / (float) _hist_enc_counter;
            sq_savg = (float) _enc_counter * (savg * savg);
            rtmp = (float) sqrt((double) (((float) _sq_enc_diff - sq_savg) / 
                                          (float) (_enc_counter - 1L)));
            fprintf(_log_ptr, "   Average encoder-calculated position difference: %f  and standard deviation: %g.\n", 
                            savg, rtmp);
          }
        }
        fprintf(_log_ptr, "Horizontal bed positions: %ld   Vertical bed positions: %ld.\n", 
                        _horiz_bed_cnt, _vert_bed_cnt);
        fprintf(_log_ptr, "Singles: %I64d.\n", _singles_counter);
        fprintf(_log_ptr, "  Pt Src singles: %I64d   Event singles: %I64d.\n", 
                        _ptsrc_singles_counter, _event_singles_counter);
        fprintf(_log_ptr, "    Invalid crystal events: %I64d.\n", 
                        _invalid_crystal_counter);
        fprintf(_log_ptr, "Total unknown events: %I64d   Total unknown tag events: %I64d.\n", 
                        _unk_event_counter, _unk_tag_counter);
        fprintf(_log_ptr, "  Unhistogrammed events: %I64d   Unused events: %I64d.\n", 
                        _skip_counter, _unused_counter);
        fprintf(_log_ptr, "Total sync errors: %I64d.\n",  _sync_error_counter);
        fprintf(_log_ptr, "  Number of bytes lost: %I64d   Total packet loss: %I64d.\n", 
                        _sync_bytes_lost, (_sync_bytes_lost / (int64_t) _packet_size));
        fprintf(_log_ptr, "Total events: %I64d   Total data: %I64d.\n", 
                        _event_counter, _tevent_counter);
      }
      fprintf(stdout, "  First time mark: %ld    last time mark: %ld.\n", 
                      _first_time_mark, _last_time_mark);
      fprintf(stdout, "Point source positions: %ld   Axial position errors: %d.\n", 
                      _ptsrc_cnt, _axial_errcnt);
      /* Check for listmode data */
      if (file_type == ListModeData) {
        fprintf(stdout, "  Optical count: %d   extras: %d.\n", 
                        _optical_cnt, _extra_optical);
        fprintf(stdout, "Minimum encoder-calculated position difference: %d   at time %d.\n", 
                        _min_enc_diff, _min_enc_diff_time);
        fprintf(stdout, "   Maximum encoder-calculated position difference: %d   at time %d.\n", 
                        _max_enc_diff, _max_enc_diff_time);
        /* Make sure that there's at least "1" */
        if (_enc_counter > 1L) {
          /* Calculate average and standard deviation */
          savg = (float) _tot_enc_diff / (float) _hist_enc_counter;
          sq_savg = (float) _enc_counter * (savg * savg);
          rtmp = (float) sqrt((double) (((float) _sq_enc_diff - sq_savg) / 
                                        (float) (_enc_counter - 1L)));
          fprintf(stdout, "   Average encoder-calculated position difference: %f  and standard deviation: %g.\n", 
                          savg, rtmp);
        }
      }
      fprintf(stdout, "Horizontal bed positions: %ld   Vertical bed positions: %ld.\n", 
                      _horiz_bed_cnt, _vert_bed_cnt);
      fprintf(stdout, "Singles: %I64d.\n", _singles_counter);
      fprintf(stdout, "  Pt Src singles: %I64d   Event singles: %I64d.\n", 
                      _ptsrc_singles_counter, _event_singles_counter);
      fprintf(stdout, "    Invalid crystal events: %I64d.\n", 
                      _invalid_crystal_counter);
      fprintf(stdout, "Total unknown events: %I64d   Total unknown tag events: %I64d.\n", 
                      _unk_event_counter, _unk_tag_counter);
      fprintf(stdout, "  Unhistogrammed events: %I64d   Unused events: %I64d.\n", 
                      _skip_counter, _unused_counter);
      fprintf(stdout, "Total sync errors: %I64d.\n", _sync_error_counter);
      fprintf(stdout, "  Number of bytes lost: %I64d   Total packet loss: %I64d.\n", 
                      _sync_bytes_lost, (_sync_bytes_lost / (int64_t) _packet_size));
      fprintf(stdout, "Total events: %I64d   Total data: %I64d.\n", 
                      _event_counter, _tevent_counter);
    }
    /* Free the created mapping structure for consistency processing, if needed */
    if (_pconsist_map != NULL) Free_Fourier_Rebin_Map(_pconsist_map);
    /* "Free" the created PET "study" structure */
    if (_pStudy != NULL) free((void *) _pStudy);
    /* "Free" any created arrays inside the histogram data structure */
    free_hist_data(&_hist_data);
    
    /* Check for a listmode buffer */
    //if (_listbuf != NULL) free((void *) _listbuf);
    
    /* Close ALL files */       
    if (_bucket_ptr != NULL) fclose(_bucket_ptr);
    if (_bin_txsrc_ptr != NULL) fclose(_bin_txsrc_ptr);
    if (_bin_txcalc_ptr != NULL) fclose(_bin_txcalc_ptr);
    if (_bin_offdet_ptr != NULL) fclose(_bin_offdet_ptr);
    if (_txsrc_ptr != NULL) fclose(_txsrc_ptr);
    if (_horiz_bed_ptr != NULL) fclose(_horiz_bed_ptr);
    if (_vert_bed_ptr != NULL) fclose(_vert_bed_ptr);
    if (_plane_profile_ptr != NULL) fclose(_plane_profile_ptr);
    if (_geom_ptr != NULL) fclose(_geom_ptr);
    if (_crys_ptr != NULL) fclose(_crys_ptr);
    if (_eff_ptr != NULL) fclose(_eff_ptr);
    
    /* Check for output TX scatter correction file */
    if (_pscat_info != NULL) {
      ErrStr = Close_Data_File(_pscat_info);
      /* Check for errors */ 
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        Errflg = FAILURE;
      }
    }
    /* Check for a "blank" file */
    if (_pblank_info != NULL) {
      ErrStr = Close_Data_File(_pblank_info);
      /* Check for errors */ 
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        Errflg = FAILURE;
      }
    }
    /* Check for remapping */
    if (_remap) {
      /* Close file, if needed */
      if (_remap_ptr != NULL) fclose(_remap_ptr);
      /* Check for "freeing" data structures */
      if (_remap_sino != NULL) free((void *) _remap_sino);
      if (_remap_fsino != NULL) free((void *) _remap_fsino);
      if (_proj_map != NULL) free((void *) _proj_map);
      if (_angle_map != NULL) free((void *) _angle_map);
      if (_proj_frac0 != NULL) free((void *) _proj_frac0);
      if (_proj_frac1 != NULL) free((void *) _proj_frac1);
      if (_angle_frac0 != NULL) free((void *) _angle_frac0);
      if (_angle_frac1 != NULL) free((void *) _angle_frac1);
    }
    /* Check for gating listmode data "pointers" - close if open */
    for (i = 0; i < MAX_GATES; i++) {
      if (_pgate_info[i] != NULL) {
        ErrStr = Close_Data_File(_pgate_info[i]);
        /* Check for errors */ 
        if (ErrStr != NULL) {
          if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
          fprintf(stderr, "%s\n", ErrStr);
          Errflg = FAILURE;
        }
      }
    }
    
    /* Check for listmode or data file - close works both ways */
    if (_plist_info != NULL) {
      ErrStr = Close_Data_File(_plist_info);
      /* Check for errors */ 
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        Errflg = FAILURE;
      }
    }
    /* Check for output file */
    if (_pout_info != NULL) {
      ErrStr = Close_Data_File(_pout_info);
      /* Check for errors */ 
      if (ErrStr != NULL) {
        if (_log_ptr != NULL) fprintf(_log_ptr, "%s\n", ErrStr);
        fprintf(stderr, "%s\n", ErrStr);
        Errflg = FAILURE;
      }
    }
    
    /* Check for log and other files being opened */
    if (_log_ptr != NULL) fclose(_log_ptr);
    if (_debug_ptr != NULL) fclose(_debug_ptr);
    
    if (Errflg) exit(1);

	free(prompt_Boot_Coeff);
	free(delay_Boot_Coeff);

    exit(0);
    
}    
        
