#!/usr/bin/env python
#
# plot the cross-correlation and L2-norm between reference and output seismograms
#
from __future__ import print_function

import sys
import glob
import os

try:
    import numpy as np
except:
    print("Error importing numpy, check if numpy module is installed")
    print("")
    # python version
    print("python version:")
    print(sys.version)
    print("")
    # import module paths
    print("module paths:")
    for path in sys.path:
        print(path)
    print("")
    sys.exit(1)


# tolerance values
TOL_CORR = 0.8
TOL_ERR = 0.01
TOL_SHIFT = 0.01

###############################################################
# USER PARAMETERS

# computes correlations within a moving window
# (set either to False or True)
USE_SUB_WINDOW_CORR = False

# for moving window correlations:
# approximate minimum period of simulation
# (default: NEX = 80 -> T_min = 256/80 * 17 s = 54.4 s)
TMIN = 54.4

# filtering
# default setting
default_filter  = 'bandpass'
default_lowcut  = 0.001       # 1 mHz
default_highcut = 1.0         # 1 Hz
default_order   = 4

# plotting
# trace difference - multiplication factor
diff_multiply_factor = 10

###############################################################

# filtering
def apply_filter(data, dt, filter_type='bandpass', lowcut=None, highcut=None, order=4):
    """
    Apply Butterworth filter to seismogram data

    Parameters:
        data: input signal
        dt: sampling interval
        filter_type: 'lowpass', 'highpass', or 'bandpass'
        lowcut: low cutoff frequency (Hz)
        highcut: high cutoff frequency (Hz)
        order: filter order

    Returns:
        filtered data
    """
    # scipy filter
    from scipy import signal

    # Calculate sampling frequency
    fs = 1.0 / dt
    nyquist = 0.5 * fs

    #print(f"  filter: Nyquist = {nyquist:.4f} Hz | sampling interval = {dt}")

    if filter_type == 'lowpass':
        if highcut is None:
            raise ValueError("highcut frequency must be specified for lowpass filter")
        # Normalize the frequencies by the Nyquist frequency
        normal_cutoff = highcut / nyquist
        #b, a = signal.butter(order, normal_cutoff, btype='low', analog=False)
        # Use second-order sections format (output='sos' instead of the default 'ba')
        sos = signal.butter(order, normal_cutoff, btype='low', analog=False, output='sos')

    elif filter_type == 'highpass':
        if lowcut is None:
            raise ValueError("lowcut frequency must be specified for highpass filter")
        # Normalize the frequencies by the Nyquist frequency
        normal_cutoff = lowcut / nyquist
        #b, a = signal.butter(order, normal_cutoff, btype='high', analog=False)
        # Use second-order sections format (output='sos' instead of the default 'ba')
        sos = signal.butter(order, normal_cutoff, btype='high', analog=False, output='sos')

    elif filter_type == 'bandpass':
        if lowcut is None or highcut is None:
            raise ValueError("Both lowcut and highcut frequencies must be specified for bandpass filter")
        # Normalize the frequencies by the Nyquist frequency
        low = lowcut / nyquist
        high = highcut / nyquist
        # check low < high
        if low > high:
            raise ValueError("Invalid lowcut > highcut frequency, make sure lowcut is smaller than highcut")
        #b, a = signal.butter(order, [low, high], btype='band', analog=False)
        # Use second-order sections format (output='sos' instead of the default 'ba')
        sos = signal.butter(order, [low, high], btype='band', analog=False, output='sos')
    else:
        raise ValueError(f"Unknown filter type: {filter_type}")

    # Apply the filter forward and backward (zero-phase shift)
    #filtered_data = signal.filtfilt(b, a, data)
    # Use second-order sections format
    filtered_data = signal.sosfiltfilt(sos, data)

    return filtered_data


def apply_interpolation(ref0, ref_time, syn0, syn_time):
    """
    interpolates ref trace to match time step size of syn trace
    """
    # common length
    length = min(len(ref0),len(syn0))
    # checks if anything to do
    if length <= 1: return ref0, ref_time, syn0, syn_time

    # interpolates to have same time step
    dt_syn = syn_time[1] - syn_time[0]

    # determines common start/end time
    t_start = max(ref_time[0],syn_time[0])
    t_end = min(ref_time[-1],syn_time[-1])

    # common start time index
    i1 = 0
    while True:
        if syn_time[i1] < t_start:
            i1 += 1
        else:
            break
    # common end time index
    i2 = length-1
    while True:
        if syn_time[i2] > t_end:
            i2 -= 1
        else:
            break

    # determines new trace length
    length = i2 - i1 + 1

    syn0 = syn0[i1:i2+1]
    syn_time = syn_time[i1:i2+1]

    # interpolates reference trace to match timing of syn trace in output dir
    tr_interp = np.interp(syn_time, ref_time, ref0)

    # debug - show interpolated trace
    if 1 == 0:
        import matplotlib.pyplot as plt
        plt.plot(ref_time, ref0, '-', color='red', linewidth=0.8, label="ref - original")
        plt.plot(syn_time, tr_interp, '-', color='blue', linewidth=1.0, label="ref - interpolated")
        plt.plot(syn_time, tr_interp, 'o', color='black', markersize=1.5)
        plt.plot(syn_time, syn0, '-', color='orange', linewidth=1.0, label="syn")
        plt.legend()
        plt.show()

    # sets new reference trace for comparison
    ref0 = tr_interp
    ref_time = syn_time

    return ref0, ref_time, syn0, syn_time


def get_cross_correlation_timeshift(x,y,dt):
    """
    computes the time shift of the maximum cross-correlation of signal x with respect to y
    """
    # checks signals
    if len(x) != len(y):
        print("Error: lengths in cross-correlation don't match")
        return 1.e30

    # cross-correlation length
    signal_length = len(x)
    length = 2 * signal_length - 1

    # cross-correlation array
    crosscorrelation = np.correlate(x, y, mode='full')

    # index of maximum (between [0,2 * signal_length - 1]
    indexmax = np.argmax(crosscorrelation)

    # position (negative -> signal shifted to right, positive -> signal shifted to left)
    # time lag (will have steps of dt)
    lag = (indexmax + 1) - signal_length

    # subsample precision
    maxval = crosscorrelation[indexmax]

    # gets values left/right from maximum value
    if indexmax >= 1 and indexmax < length-1:
        val_left = crosscorrelation[indexmax-1]
        val_right = crosscorrelation[indexmax+1]
    elif indexmax == 0:
        # wrap-around values
        val_left = crosscorrelation[length-1]
        val_right = crosscorrelation[1]
    elif indexmax == length-1:
        # wrap-around values
        val_left = crosscorrelation[indexmax-1]
        val_right = crosscorrelation[0]

    # quadratic interpolation will give this maximum
    # see: http://www.dsprelated.com/freebooks/sasp/Peak_Detection_Steps_3.html
    if np.abs(val_left - 2.0*maxval + val_right) > 1.e-12:
        peak_shift = 0.5 * (val_left - val_right) / (val_left - 2.0*maxval + val_right)
    else:
        peak_shift = 0.0

    # adds subsample shift
    lag += peak_shift

    # cross-correlation time lag
    time_shift = lag * dt

    return time_shift


def plot_correlations(out_dir,ref_dir):
    """
    plots correlation and L2-norm values between reference and output seismograms
    """
    print('comparing seismograms')
    print('  reference directory: %s' % ref_dir)
    print('  output directory   : %s\n' % out_dir)

    # checks if directory exists
    if not os.path.isdir(ref_dir):
        print("Please check if directory exists: ",ref_dir)
        sys.exit(1)
    if not os.path.isdir(out_dir):
        print("Please check if directory exists: ",out_dir)
        sys.exit(1)

    # seismogram file ending
    # * global version: ending = '.sem.ascii' # MX*.sem.ascii, ..
    # * cartesian version: ending = '.semd', ..
    ending = '.sem*' # .semd, .semv, .sema, .semp, ..

    # gets seismograms
    files = glob.glob(out_dir + '/*' + ending)
    if len(files) == 0:
        print("no seismogram files with ending ",ending," found")
        print("Please check directory: ",out_dir)
        sys.exit(1)

    files.sort()

    # gets time step size from first file
    syn_file = files[0]

    print("  time step: reading from first file ",syn_file)
    syn_time = np.loadtxt(syn_file)[:, 0]
    dt = syn_time[1] - syn_time[0]

    print("  time step: size = ",dt)
    # warning
    if dt <= 0.0:
        print("** warning: invalid time step size for file ",files[0])

    # determines window length
    if USE_SUB_WINDOW_CORR:
        # moving window
        print("  using correlations in moving sub-windows")
        print("  minimum period: ",TMIN)
        # checks
        if dt <= 0.0:
            # use no moving window
            window_length = len(syn_time) - 1
        else:
            # window length for minimum period
            window_length = int(TMIN/dt)

        print("  moving window length: ",window_length)

    # initializes filter options
    use_filter = False
    filter_type = default_filter
    lowcut = default_lowcut
    highcut = default_highcut
    order = default_order

    # filter setup
    if "--filter" in sys.argv:
        use_filter = True
    if "--filter-type" in sys.argv:
        use_filter = True
        idx = sys.argv.index("--filter-type")
        filter_type = sys.argv[idx + 1]
    if "--lowcut" in sys.argv:
        use_filter = True
        idx = sys.argv.index("--lowcut")
        lowcut = float(sys.argv[idx + 1])
    if "--highcut" in sys.argv:
        use_filter = True
        idx = sys.argv.index("--highcut")
        highcut = float(sys.argv[idx + 1])
    if "--filter-order" in sys.argv:
        use_filter = True
        idx = sys.argv.index("--filter-order")
        order = int(sys.argv[idx + 1])

    # user info
    if use_filter:
        print("")
        if filter_type == 'bandpass':
            print(f"using filter '{filter_type}' | lowcut {lowcut} (Hz) / highcut {highcut} (Hz) / order {order}")
        elif filter_type == 'lowpass':
            print(f"using filter '{filter_type}' | highcut-off {highcut} (Hz)")
        elif filter_type == 'highpass':
            print(f"using filter '{filter_type}' | lowcut-off {lowcut} (Hz)")
        else:
            raise ValueError(f"Unknown filter type: {filter_type} - Please check spelling...")

        # Calculate sampling frequency
        fs = 1.0 / dt
        nyquist = 0.5 * fs
        print(f"  filter: Nyquist = {nyquist:.4f} Hz | sampling interval = {dt}")

        # check highcut value
        if filter_type == 'bandpass' or filter_type == 'lowpass':
            # digital filter critical frequencies must be 0 < Wn < 1
            # highcut must be f_highcut < fs/2 = f_Nyquist
            if highcut >= nyquist:
                print("")
                print(f"** warning: chosen highcut-off frequency {highcut} Hz must be < Nyquist frequency {nyquist} Hz")
                # remove small margin to stay < 1
                highcut = nyquist - 1.e-5
                print(f"            using highcut-off frequency {highcut} Hz for filtering")

    # info
    if "--interpolate" in sys.argv:
        print("")
        print("interpolating traces")
        print(f"  using time step size {dt} from files in directory {out_dir}")

    print("")
    print("comparing ",len(files),"seismograms")
    print("")

    # outputs table header
    print("\n|%-30s| %13s| %13s| %13s|" % ('file name', 'corr', 'err', 'time shift'))

    # counter
    n = 0

    corr_min = 1.0
    err_max = 0.0
    shift_max = 0.0

    for f in files:
        # build reference and synthetics file names
        # specfem file: **network**.**station**.**comp**.sem.ascii
        fname = os.path.basename(f)
        names = str.split(fname,".")

        # trace
        net = names[0]
        sta = names[1]
        cha = names[2]

        # filenames
        ref_file = os.path.join(ref_dir, fname)
        syn_file = os.path.join(out_dir, fname)

        # makes sure files are both available
        if not os.path.isfile(ref_file):
            print("  file " + ref_file + " not found")
            continue
        if not os.path.isfile(syn_file):
            print("  file " + syn_file + " not found")
            continue

        # numpy: reads in file data
        ref_data = np.loadtxt(ref_file)
        ref_time = ref_data[:, 0]
        ref0 = ref_data[:, 1]

        syn_data = np.loadtxt(syn_file)
        syn_time = syn_data[:, 0]
        syn0 = syn_data[:, 1]

        # Apply interpolation if requested
        if "--interpolate" in sys.argv:
            # trace interpolation
            ref0, ref_time, syn0, syn_time = apply_interpolation(ref0, ref_time, syn0, syn_time)

        # time step size in reference file
        dt_ref = ref_time[1] - ref_time[0]
        dt_syn = syn_time[1] - syn_time[0]

        # mismatch warning - between files in same output directory
        if abs(dt_syn - dt)/dt > 1.e-5:
            print("** warning: mismatch of time step size of files in directory %s : dt (first file) / dt (current file)  = %e / %e" %(out_dir,dt,dt_syn))

        # mismatch warning - between reference and output directory files
        if abs(dt_syn - dt_ref)/dt_syn > 1.e-5:
            print("** warning: mismatch of time step size in both files syn/ref = %e / %e" %(dt_syn,dt_ref))

        # cuts common length
        length = min(len(ref0),len(syn0))
        if length <= 1: continue

        # length warning
        if len(ref0) != len(syn0):
            print("** warning: mismatch of file length in both files syn/ref    = %d / %d" %(len(syn0),len(ref0)))

        # compares traces of same length
        ref = ref0[0:length]
        syn = syn0[0:length]

        ref_time = ref_time[0:length]
        syn_time = syn_time[0:length]

        # Apply filter if requested
        if use_filter:
            # filter
            ref = apply_filter(ref, dt_ref, filter_type, lowcut, highcut, order)
            syn = apply_filter(syn, dt_syn, filter_type, lowcut, highcut, order)

        # least square test
        norm = np.linalg.norm

        # normalized by power in reference solution
        fac_norm = norm(ref)
        # or normalized by power in (ref*syn)
        #sqrt = np.sqrt
        #fac_norm = sqrt(norm(ref)*norm(syn))

        if fac_norm > 0.0:
            err = norm(ref-syn)/fac_norm
        else:
            err = norm(ref-syn)

        # correlation test
        # total length
        if norm(ref) > 0.0 and norm(syn) > 0.0:
            corr_mat = np.corrcoef(ref, syn)
        else:
            if norm(ref-syn) > 0.0:
                corr_mat = np.cov(ref-syn)
            else:
                # both zero traces
                print(f"** warning: comparing zero traces {fname}")
                corr_mat = 1.0
        corr = np.min(corr_mat)

        # time shift
        if fac_norm > 0.0:
          # shift (in s) by cross correlation
          shift = get_cross_correlation_timeshift(ref,syn,dt_syn)
        else:
          # no correlation with zero trace
          shift = 0.0

        # correlation in moving window
        if USE_SUB_WINDOW_CORR:
            # moves window through seismogram
            for i in range(0,length-window_length+1):
                # windowed signals
                x = ref[i:i+window_length]
                y = syn[i:i+window_length]

                # correlations
                corr_win = np.corrcoef(x, y)
                corr_w = np.min(corr_win)
                corr = min(corr, corr_w)

                # cross-correlation array
                shift_w = get_cross_correlation_timeshift(x,y,dt_syn)
                if abs(shift) < abs(shift_w): shift = shift_w

        # statistics
        corr_min = min(corr, corr_min)
        err_max = max(err, err_max)
        if abs(shift_max) < abs(shift): shift_max = shift

        # info string
        info = ""
        if corr < TOL_CORR:   info += "  poor correlation"
        if err > TOL_ERR:     info += "      poor match"
        if abs(shift) > TOL_SHIFT: info += "      significant shift"

        # print results to screen
        print("|%-30s| %13.5f| %13.5le| %13.5le| %s" % (fname, corr, err, shift, info))

        # counter
        n += 1

        # figure plotting
        if "--show" in sys.argv or "--show-diff" in sys.argv:
            # plotting
            import matplotlib.pyplot as plt

            # see: https://matplotlib.org/stable/gallery/style_sheets/style_sheets_reference.html
            plt.style.use('tableau-colorblind10')
            #plt.style.use('classic')     # default, classic, fast, ..

            fig,ax = plt.subplots(figsize=(18, 6))
            # turn axis off
            ax.spines['right'].set_visible(False)
            ax.spines['top'].set_visible(False)
            ax.tick_params(top=False, right=False)

            ax.plot(syn_time, syn, '-', linewidth=1.2, label=f"{syn_file}")
            ax.plot(ref_time, ref, '-', linewidth=1.2, label=f"{ref_file}")

            if "--show-diff" in sys.argv:
                # trace difference
                diff = ref - syn
                diff *= diff_multiply_factor  # multiply by factor
                ax.plot(ref_time, diff, '--', linewidth=1.0, color=(0.3,0.3,0.3), label=f"difference (x {diff_multiply_factor})")

            ax.set_xlabel('time (s)', fontsize=10)
            ax.ticklabel_format(style='scientific', axis='y', scilimits=(-1,1))
            ax.legend(loc='upper left',frameon=False)  # or 'lower right'

            plt.suptitle(f'{fname}',fontsize=14, fontweight='bold')
            plt.tight_layout()
            plt.show()

    # check if any comparison done
    if n == 0:
        # values indicating failure
        corr_min = 0.0
        err_max = 1.e9
        shift_max = 1.e9

    # print min(coor) max(err)
    print("|---------------------------------------------------------------------------|")
    print("|%30s| %13.5f| %13.5le| %13.5le|" % ('min/max', corr_min, err_max, shift_max))

    # output summary
    print("\nsummary:")
    print("%d seismograms compared\n" % n)
    if n == 0:
        print("\nno seismograms found for comparison!\n\n")

    print("correlations: values 1.0 perfect, < %.1f poor correlation" % TOL_CORR)
    if corr_min < TOL_CORR:
        print("              poor correlation seismograms found")
    else:
        print("              no poor correlations found")
    print("")

    print("L2-error    : values 0.0 perfect, > %.2f poor match" % TOL_ERR)
    if err_max > TOL_ERR:
        print("              poor matching seismograms found")
    else:
        print("              no poor matches found")
    print("")

    print("Time shift  : values 0.0 perfect, > %.2f significant shift" % TOL_SHIFT)
    if abs(shift_max) > TOL_SHIFT:
        print("              significant time shift in seismograms found")
    else:
        print("              no significant time shifts found")
    print("")


def usage():
    print("usage: ./compare_seismogram_correlations.py directory1/ directory2/")
    print("                                            [--filter] [--filter-type type] [--lowcut val] [--highcut val] [--filter-order val]")
    print("                                            [--interpolate]")
    print("                                            [--show] [--show-diff]")
    print("  with")
    print("    directory1 - directory holding seismogram files (***.sem.ascii),")
    print("                    e.g. OUTPUT_FILES/")
    print("    directory2 - directory holding corresponding reference seismogram files,")
    print("                    e.g. OUTPUT_FILES_reference_OK/")
    print(f"    filter             - Apply frequency filter to seismograms")
    print(f"    filter-type type   - Filter type, e.g., lowpass, highpass, bandpass (default: {default_filter})")
    print(f"    lowcut val         - Low cutoff frequency, val in Hz (for highpass/bandpass, default: {default_lowcut} Hz)")
    print(f"    highcut val        - High cutoff frequency, val in Hz (for lowpass/bandpass, default: {default_highcut} Hz)")
    print(f"    filter-order val   - Butterworth filter order (default: {default_order})")
    print(f"    interpolate        - interpolate traces to match time step size for comparison")
    print(f"    show               - plot each trace comparison")
    print(f"    show-diff          - plot each trace comparison together with their difference (scaled x {diff_multiply_factor})")
    sys.exit(1)


if __name__ == '__main__':
    # gets arguments
    if len(sys.argv) < 3: usage()

    out_dir = sys.argv[1]
    ref_dir = sys.argv[2]

    # compare seismograms
    plot_correlations(out_dir,ref_dir)

