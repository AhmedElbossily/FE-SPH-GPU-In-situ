# Live GNUplot monitor for PID_extrusion_log.csv.
#
# Usage:
#   gnuplot -c plot_pid_live.gp [CSV_FILE] [REFRESH_SECONDS] [OUTPUT_PNG]
#
# CSV_FILE defaults to the build_try_300 log below.  Press Ctrl+C in the
# launching terminal to stop the monitor.  When OUTPUT_PNG is supplied, the
# image is overwritten after every refresh instead of opening a GUI window.

default_datafile = "/data/1Elbossil/Elizabeth/SPH_FE_300rpm/build_try_300/Results_summary/PID_extrusion_log.csv"
datafile = (ARGC >= 1 && strlen(ARG1) > 0) ? ARG1 : default_datafile
refresh_seconds = 1.0
save_png = (ARGC >= 3 && strlen(ARG3) > 0)
output_png = save_png ? ARG3 : ""

if (refresh_seconds <= 0.0) {
    print "REFRESH_SECONDS must be greater than zero"
    exit error
}

if (save_png) {
    set terminal pngcairo size 1100,800 enhanced
} else {
    set terminal qt 0 size 1100,800 enhanced title "PID extrusion live monitor"
}

set datafile separator comma
set grid xtics ytics
set border linewidth 1.2
set key outside right center
set tics out

if (save_png) {
    print sprintf("Watching %s every %.3g s and updating %s (Ctrl+C to stop)", \
                  datafile, refresh_seconds, output_png)
} else {
    print sprintf("Watching %s every %.3g s (Ctrl+C to stop)", \
                  datafile, refresh_seconds)
}

waiting_for_data = 0
while (1) {
    # Skip the CSV header.  Re-reading the whole file also handles a new run
    # replacing/truncating the log while this monitor remains open.
    stats datafile every ::1 using 1 nooutput

    if (!exists("STATS_records") || STATS_records < 1) {
        if (!waiting_for_data) {
            print sprintf("Waiting for PID samples in %s ...", datafile)
            waiting_for_data = 1
        }
        pause refresh_seconds
        continue
    }

    waiting_for_data = 0
    latest_ct = STATS_max

    if (save_png) {
        set output output_png
    }

    set multiplot layout 2,1 rowsfirst \
        title sprintf("PID extrusion control — latest ct = %.3f s", latest_ct) \
        font ",14"

    set xrange [*:*]
    set yrange [*:*]
    set format x ""
    unset xlabel
    set ylabel "Force [kN]"
    set title "Target and measured force"
    plot datafile every ::1 using 1:(-$2) with lines linewidth 2 dashtype 2 \
             linecolor rgb "#D62728" title "fz_target", \
         datafile every ::1 using 1:(-$3) with lines linewidth 1.5 \
             linecolor rgb "#1F77B4" title "fz_measured"

    set xrange [*:*]
    set yrange [*:*]
    set format x "%g"
    set xlabel "Time [s]"
    set ylabel "Velocity [mm/s]"
    set title "Velocity command"
    plot datafile every ::1 using 1:(-$7) with lines linewidth 1.5 \
             linecolor rgb "#2CA02C" title "velocity"

    unset multiplot
    if (save_png) {
        unset output
    }
    pause refresh_seconds
}
