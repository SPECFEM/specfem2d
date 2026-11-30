#!/usr/bin/env python
# SPECFEM2D
#
# creates adjoint source for an amplitude kernel
# according to Tromp et al. (2005), eq. (75)
#
# requirements:
#   - numpy
#   - scipy
#   - matplotlib
#
from __future__ import absolute_import, division, print_function

import os
import sys

############################################################
## user parameters

# select time-domain taper:
#   cosine == 1 - default
#   boxcar == 2
#   Welch  == 3
TAPER_TYPE = 1

############################################################

# initializes global variables
type = 0              # adjoint source type
file_syn = ""         # synthetics file
file_dat = None       # data file
show_figures = False  # show matplotlib figures
signal_window_start = None
signal_window_end = None

try:
    import numpy as np
except:
    print("Error importing numpy, please install numpy package first...")
    sys.tracebacklimit=0
    raise Exception("Importing numpy failed")

try:
    import matplotlib.pyplot as plt
except:
    print("Error importing pyplot from matplotlib, please install matplotlib package first...")
    sys.tracebacklimit=0
    raise Exception("Importing matplotlib failed")

try:
    import scipy
except:
    print("Error importing scipy, please install scipy package first...")
    sys.tracebacklimit=0
    raise Exception("Importing scipy failed")

def integrate(f, dt):
    """
    integrates trace f using cumulative 3-point parabolic integration (simple Simpson's rule);
    assumes trace starts from zero
    """
    n = len(f)
    out = np.zeros(n)
    if n == 2:
        out[1] = 0.5 * dt * (f[0] + f[1])
    elif n > 2:
        steps = np.empty(n - 1)
        steps[:-1] = (dt / 12.0) * (5.0 * f[:-2] + 8.0 * f[1:-1] - f[2:])
        steps[-1] = (dt / 12.0) * (-f[-3] + 8.0 * f[-2] + 5.0 * f[-1])
        out[1:] = np.cumsum(steps)
    return out


def differentiate(f, dt):
    """
    differentiates trace f using 2nd-order central differences;
    sets end points to zero
    """
    out = np.zeros(len(f))
    out[1:-1] = (f[2:] - f[:-2]) / (2.0 * dt)

    # 2nd-order scheme
    #n = len(f)
    #for i in range(1,n-1):
    #    # central finite difference (2nd-order scheme)
    #    val = (f[i+1] - 2.0 * f[i] + f[i-1]) / (dt**2)
    #    # adding value
    #    out[i] = val

    # 4th-order scheme
    #n = len(f)
    #for i in range(2,n-2):
    #    # central finite difference (4th-order scheme)
    #    val = ( - 1.0/12.0 * f[i+2] + 4.0/3.0 * f[i+1] - 5.0/2.0 * f[i] + 4.0/3.0 * f[i-1] - 1.0/12.0 * f[i-2] ) / (dt**2)
    #    # adding value
    #    out[i] = val

    return out


def print_trace_stats(syn,dat,dt=None):
    """
    print stats about the traces: integrated waveform difference and power

    synthetics and data are 2-d arrays, with trace[:,0] time and trace[:,1] data values
    """
    length = len(syn[:,1])
    if length <= 1:
        print("Error integral measures: traces too short %i" % length)
        sys.exit(1)

    # time step
    if dt == None:
        dt = syn[1,0] - syn[0,0]

    # integrals
    m_syn = 0.5 * np.sum( syn[:,1]**2 ) * dt

    if not dat is None:
      m_dat = 0.5 * np.sum( dat[:,1]**2 ) * dt
      m_diff = 0.5 * np.sum( (dat[:,1]-syn[:,1])**2 ) * dt

    print("stats:")
    print("  trace length: %i" % len(syn[:,1]))
    print("  time step dt: %f" % dt)
    print("  syn min/max   = {} / {}".format(syn[:,1].min(),syn[:,1].max()))
    print("  syn integral  = {}".format(m_syn))

    if not dat is None:
        print("  dat min/max   = {} / {}".format(dat[:,1].min(),dat[:,1].max()))
        print("  dat integral = {}".format(m_dat))
        print("  difference integrated = {}".format(m_diff))
    print("")


def get_time_window_taper(trace,time,t_start,t_end):
    """
    defines the time window W(t) between [t_start,t_end]

    trace and time are 1-d arrays, with time[:] and trace[:] data values
    """
    global TAPER_TYPE,show_figures,file_syn

    # checks start/end
    if t_start > t_end:
        tmp = t_start
        t_start = t_end
        t_end = tmp

    # time window length
    n = len(trace)
    for i in range(n):
        if time[i] < t_start: i_start = i
        if time[i] <= t_end: i_end = i

    length_window = i_end - i_start + 1

    print("Taper:")
    if TAPER_TYPE == 1:
        print("  type           = Cosine")
    elif TAPER_TYPE == 2:
        print("  type           = Boxcar")
    elif TAPER_TYPE == 3:
        print("  type           = Welch")
    else:
        print(f"  type           = {TAPER_TYPE}")
    print("  time start/end = %f / %f " % (t_start,t_end))
    print("  trace length   = %i" % n)
    print("  window length  = %i" % length_window)
    print("")

    taper = np.zeros(n)

    # creates time window
    if TAPER_TYPE == 1:
        # cosine taper
        # for time-domain cosine taper: 1 - [cos(t)]^(ipwr)
        power_taper = 10

        for i in range(i_start,i_end+1):
            taper[i] = 1.0 - np.cos(np.pi*(i-i_start)/length_window)**power_taper

    elif TAPER_TYPE == 2:
        # boxcar taper
        for i in range(i_start,i_end+1):
            taper[i] = 1.0

    elif TAPER_TYPE == 3:
        # Welch taper
        factor = (2.0/length_window)**2

        for i in range(i_start,i_end+1):
            taper[i] = 1.0 - factor*((i-i_start) - length_window/2.0)**2

    else:
        print("Error invalid TAPER_TYPE: %i - must be 1,2 or 3" % TAPER_TYPE)
        sys.exit(1)

    if show_figures:
        #plt.figure()
        plt.subplots(figsize=(12, 8), nrows=2, ncols=1)
        #plt.hold(True)
        plt.subplot(2,1,1)
        plt.title(f"Trace - {file_syn}")
        plt.plot(time,trace,'-g',label="Trace")
        plt.legend()

        plt.subplot(2,1,2)
        plt.title("Taper")
        plt.plot(time,taper,'-b',label="Window taper")
        plt.legend()

        plt.tight_layout()
        plt.show()

    return taper

def write_adjoint_trace(filename,trace_t,trace_adj):
    # open file
    f = open(filename, "w")

    # file header
    #f.write("# adjoint source: %s\n" % (filename))

    # checks time length
    if len(trace_t) < len(trace_adj):
        print(f"Error invalid data lengths to write adjoint trace: length t = {len(trace_t)} / adj = {len(trace_adj)}")
        sys.exit(1)

    # format: #time #adjoint_source_value
    for ii in range(len(trace_adj)):
        time = trace_t[ii]
        val = trace_adj[ii]
        f.write("{}\t{}\n".format(time,val))

    # numpy save
    #xy = np.empty(shape=(0,2))
    #for ii in range(len(adj)):
    #    time = trace_t[ii]
    #    xy = np.append(xy,[[time,trace_adj[ii]]],axis=0)
    ## saves as ascii
    #np.savetxt(f, xy, fmt="%f\t%f")

    # closes file
    f.close()



def create_adjoint_source(type,file_syn,file_dat,signal_window_start,signal_window_end):
    """
    takes two traces (data and synthetics) and computes the adjoint source for an attenuation kernel
    """
    global show_figures

    # initializes
    syn = None
    dat = None

    # user output
    print("adjoint source:")
    if type == 1:
        print("  type: ",type," - for cross-correlation traveltime kernel")
    elif type == 2:
        print("  type: ",type," - for amplitude (attenuation Q) kernel")
    else:
        print("Invalid adjoint source type, must be 1 or 2")
        sys.exit(1)

    print("  synthetics file : %s\n" % file_syn)
    if type == 2: print("  data file       : %s" % file_dat)

    # makes sure files are available
    if not os.path.isfile(file_syn):
        print("  file " + file_syn + " not found")
        sys.exit(1)
    if type == 2:
        if not os.path.isfile(file_dat):
            print("  file " + file_dat + " not found")
            sys.exit(1)

    # loads traces
    # file format:
    # #time #value
    # ..    ..
    #
    # synthetics file
    syn = np.loadtxt(file_syn)

    # data file
    if type == 2:
        dat = np.loadtxt(file_ref)

    # time
    time_syn = syn[:, 0]
    t0 = time_syn[0] # start
    t1 = time_syn[len(time_syn)-1] # end
    dt = time_syn[1] - time_syn[0]

    # synthetic trace (data values)
    trace = syn[:,1]

    # trace length
    n = len(trace)

    print("synthetics file:")
    print("  trace length = %i" % n)
    print("  time step : %f" % dt)
    print("")
    print("  start time: %f" % t0)
    print("    end time: %f" % t1)
    print("")

    # more stats
    print_trace_stats(syn,dat,dt)

    # extension (.semd,.semv.,sema,..)
    ext = os.path.splitext(file_syn)[1]

    # adjoint source
    sign = 1.0
    if type == 1:
        # traveltime adjoint source requires velocity
        adj = np.zeros(n)

        # get velocity
        if ext == ".sema":
            # assumes trace is acceleration
            print("using acceleration trace, integrates to velocity")
            adj = integrate(trace, dt)
        elif ext == ".semv":
            # assumes trace is velocity
            print("using velocity trace")
            adj = trace[:]
        else:
            # assumes trace is displacement
            print("using displacement trace, differentiates to velocity")
            adj = differentiate(trace,dt)

        # adding negative sign for cross-correlation adjoint source
        sign = - 1.0

    elif type == 2:
        # amplitude adjoint source
        # kernels following Tromp et al. (2005) eq.67
        adj = np.zeros(len(trace))

        # get displacement
        if ext == ".sema":
            # assumes trace is acceleration
            print("using acceleration trace, integrates twice to displacement")
            adj = integrate(integrate(trace, dt),dt)
        elif ext == ".semv":
            # assumes trace is velocity
            print("using velocity trace, integrates to displacement")
            adj = integrate(trace,dt)
        else:
            # assumes trace is displacement
            print("using displacement trace")
            # gets time derivative to obtain velocity
            adj = trace[:]

        # no sign change for amplitude kernel
        sign = 1.0

    else:
        print("Invalid adjoint source type, must be 1 or 2")
        sys.exit(1)

    print("")

    # taper for windowing
    t_start = t0 + 0.1 * len(time_syn) * dt
    t_end   = t1 - 0.1 * len(time_syn) * dt

    if not signal_window_start is None or not signal_window_end is None:
        # both start/end time must be specified
        if signal_window_start is None or signal_window_end is None:
            print(f"Error: signal window must have start & end time specified: start = {signal_window_start} / end = {signal_window_end}")
            sys.exit(1)

        print("signal window:")
        print("  start time: %f" % signal_window_start)
        print("    end time: %f" % signal_window_end)
        print("")

        # re-set taper
        t_start = signal_window_start
        t_end = signal_window_end

    taper = get_time_window_taper(trace,time_syn,t_start,t_end)

    # normalization factor
    print("normalization:")
    norm = dt * np.sum( taper[:] * adj[:]**2 )  # taper enters only once for norm
    print("  norm = ", norm)
    print("")

    # normalizes
    if np.abs(norm) > 0.0:
        adj /= norm
    else:
        # zero trace
        adj[:] = 0.0

    # tappered, normalized adjoint source
    adj = sign * taper[:] * adj[:]

    # work directory
    path = os.getcwd()

    # output in SEM/ directory
    if not os.path.exists("SEM"): os.mkdir("SEM")
    os.chdir("SEM")

    # filename
    fname = os.path.basename(file_syn)
    names = fname.split(".")

    # remove file ending .semd and add .adj instead
    name = '.'.join(names[0:-1])
    filename = name + ".adj"

    # file output
    write_adjoint_trace(filename,time_syn,adj)

    print("written to: ", "SEM" + "/" + filename)
    print("")

    # plotting
    if show_figures:
        plt.figure(figsize=(12, 4))
        plt.title(f"Adjoint source - {filename}")
        plt.plot(time_syn,adj,'-g',label="adjoint source")
        #plt.plot(time_syn,trace,'-b',label="tappered trace")
        plt.legend()
        plt.show()

    # changes back to work directory
    os.chdir(path)

def usage():
    print("usage: ./create_adjoint_source.py type[1==Cross-Correlation/2==Amplitude] synthetics [data] [--show] [--windowStart t_start] [--windowEnd t_end] [--taper 1/2/3]")
    print("   where")
    print("       type                 - 1 == cross-correlation adjoint source / 2 == amplitude adjoint source")
    print("       synthetics           - synthetics file, e.g. OUTPUT_FILES/AA.S0001.BXX.semd")
    print("       data                 - (optional) reference data trace, e.g. REF_DATA/AA.S0001.BXX.semd, needed for amplitude adjoint sources")
    print("       show                 - (optional) plot trace and resulting adjoint source")
    print("       windowStart t_start  - (optional) start time of signal window")
    print("       windowEnd t_end      - (optional) end time of signal window")
    print("       taper val            - (optional) taper type with val being either 1==Cosine, 2==Boxcar, or 3==Welch")


if __name__ == '__main__':
    # gets arguments
    if len(sys.argv) < 3:
        usage()
        sys.exit(1)
    else:
        type = int(sys.argv[1])
        file_syn = sys.argv[2]

    # optional for amplitude adjoint sources
    if len(sys.argv) >= 4:
        if "--" in sys.argv[3]:
            file_dat = None
        else:
            file_dat = sys.argv[3]

    # optional input options
    # taper type
    if "--taper" in sys.argv:
        # get input x-range
        idx = sys.argv.index("--taper")
        TAPER_TYPE = int(sys.argv[idx + 1]) if idx + 1 < len(sys.argv) else TAPER_TYPE

    # for showing figures
    if "--show" in sys.argv:
        show_figures = True

    # signal windowing
    if "--windowStart" in sys.argv:
        # get input x-range
        idx = sys.argv.index("--windowStart")
        signal_window_start = float(sys.argv[idx + 1]) if idx + 1 < len(sys.argv) else None

    if "--windowEnd" in sys.argv:
        # get input x-range
        idx = sys.argv.index("--windowEnd")
        signal_window_end = float(sys.argv[idx + 1]) if idx + 1 < len(sys.argv) else None

    # creates adjoint source files
    create_adjoint_source(type,file_syn,file_dat,signal_window_start,signal_window_end)


