#!/bin/bash
# Trace a running process and its children every few seconds, as a table: open files (and what they are), memory,
# and /dev/shm use. Written for the orthofinder rule, whose n150 run (2026-12-10) died of "Too many open files".
#
#   watch_job.sh PID [SECONDS] > trace.tsv
#
# One row per process with 100+ open files, plus always PID itself; stops when PID exits. The fd kinds are the
# three most common: pipe, socket, anon_inode, or the folder of a file ('/dev/shm/' holds Python's shared memory).

pid=$1
every=${2:-30}

descendants() {
    echo "$1"
    for child in $(ps -o pid= --ppid "$1"); do
        descendants "$child"
    done
}

printf 'time\tpid\tfds\trss_gb\tshm_used_gb\tmem_avail_gb\ttop_fd_kinds\tcommand\n'
while kill -0 "$pid" 2>/dev/null; do
    now=$(date +%T)
    shm=$(df -P /dev/shm | awk 'NR == 2 {printf "%.1f", $3 / 1048576}')
    avail=$(awk '/^MemAvailable/ {printf "%.0f", $2 / 1048576}' /proc/meminfo)
    for process in $(descendants "$pid"); do
        fds=$(ls /proc/"$process"/fd 2>/dev/null | wc -l)
        [ "$process" = "$pid" ] || [ "$fds" -ge 100 ] || continue
        rss=$(awk '/^VmRSS/ {printf "%.1f", $2 / 1048576}' /proc/"$process"/status 2>/dev/null)
        kinds=$(ls -l /proc/"$process"/fd 2>/dev/null | awk 'NR > 1 {sub(/.* -> /, ""); print}' \
                | sed -E 's/ \(deleted\)$//; s#^(pipe|socket|anon_inode):.*#\1#; s#/[^/]*$#/#' \
                | sort | uniq -c | sort -rn | head -3 | awk '{printf "%s=%s ", $2, $1}')
        command=$(tr '\0' ' ' < /proc/"$process"/cmdline 2>/dev/null | cut -c1-80)
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$now" "$process" "$fds" "$rss" "$shm" "$avail" "$kinds" "$command"
    done
    sleep "$every"
done
