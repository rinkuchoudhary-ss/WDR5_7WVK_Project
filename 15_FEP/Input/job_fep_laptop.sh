#!/bin/bash
#
# FEP lambda series on the Dell G7 7500 laptop:
#   Intel Core i9-10885H  -> 8 physical cores, 16 threads, single socket
#   NVIDIA TU106 (RTX 2060/2070 class mobile Turing), driver 570.133.07
#   15.25 GiB RAM, NVMe
#
# Laptop-specific things this handles that a server script does not:
#   * refuses to start on battery (yours is at 27% design capacity)
#   * blocks suspend/lid-sleep for the whole run via systemd-inhibit
#   * checks free disk space before starting
#   * defaults to 2 concurrent windows, not 8: eight cores is the limit here
#
# Run:
#   bash job_fep_laptop.sh --plan      show the plan, run nothing
#   nohup bash job_fep_laptop.sh > parallel.log 2>&1 &

set -uo pipefail
PLAN_ONLY=no; [ "${1:-}" = "--plan" ] && PLAN_ONLY=yes

FREE_ENERGY=$(pwd)
MDP=$FREE_ENERGY/MDPS
GMX=${GMX:-$(command -v gmx || echo /usr/local/gromacs/bin/gmx)}
CONF=$FREE_ENERGY/solv_ions.gro
TOP=$FREE_ENERGY/topol.top

LAMBDA_START=${LAMBDA_START:-0}
LAMBDA_END=${LAMBDA_END:-20}

# --------------------------------------------------------------------------
# 8 physical cores and one mobile GPU. 2 windows x 4 cores is the sensible
# default; benchmark 1 x 8 against it before a long run (see the end).
NJOBS=2
RESERVE_CORES=0     # set 1-2 if you want the laptop usable while this runs
MIN_FREE_GB=20      # refuse to start with less free disk than this
PME_ON=gpu          # gpu | cpu
BONDED_ON=gpu       # gpu | cpu
SKIP_DONE=yes
ALLOW_BATTERY=no    # yes = run on battery anyway (not recommended)
# --------------------------------------------------------------------------

for req in "$CONF" "$TOP" "$MDP"; do
    [ -e "$req" ] || { echo "ERROR: $req not found in $(pwd)"; exit 1; }
done
[ -x "$GMX" ] || { echo "ERROR: gmx not found at '$GMX'. Set GMX=/path/to/gmx"; exit 1; }
for s in $(seq "$LAMBDA_START" "$LAMBDA_END"); do
    for p in em_steep nvt npt md; do
        [ -f "$MDP/${p}_${s}.mdp" ] || { echo "ERROR: $MDP/${p}_${s}.mdp missing"; exit 1; }
    done
done

# ---- laptop checks ---------------------------------------------------------
on_ac () {
    local f
    for f in /sys/class/power_supply/A{C,DP}*/online; do
        [ -r "$f" ] && { [ "$(cat "$f")" = "1" ] && return 0 || return 1; }
    done
    return 0    # no AC adapter reported: assume fine rather than block
}
if ! on_ac; then
    echo "ERROR: running on battery. This job takes hours and your battery is"
    echo "       at 27% of design capacity. Plug in the charger."
    echo "       Override with ALLOW_BATTERY=yes if you really mean it."
    [ "$ALLOW_BATTERY" = yes ] || exit 1
fi

FREE_GB=$(df -BG --output=avail "$FREE_ENERGY" 2>/dev/null | tail -1 | tr -dc '0-9')
if [ -n "$FREE_GB" ] && [ "$FREE_GB" -lt "$MIN_FREE_GB" ]; then
    echo "ERROR: only ${FREE_GB} GB free here; need at least ${MIN_FREE_GB} GB."
    echo "       Your disk was 78.5% full. Free some space or lower MIN_FREE_GB."
    exit 1
fi

# ---- GPU -------------------------------------------------------------------
NGPU=0
command -v nvidia-smi >/dev/null 2>&1 && \
    NGPU=$(nvidia-smi --query-gpu=index --format=csv,noheader 2>/dev/null | wc -l)
if [ "$NGPU" -lt 1 ]; then
    echo "WARNING: nvidia-smi reports no CUDA device. Falling back to CPU-only,"
    echo "         which will be far slower. On this Optimus laptop check:"
    echo "           nvidia-smi -L         (should list the TU106)"
    echo "           prime-select query    (should not be 'intel')"
    NB_ON=cpu; PME_ON=cpu; BONDED_ON=cpu
else
    NB_ON=gpu
fi

# ---- CPU topology: one logical cpu per physical core ------------------------
CORES_FILE=$(mktemp)
lscpu -p=CPU,CORE,SOCKET,NODE 2>/dev/null | grep -v '^#' \
  | awk -F, '{node=($4==""?$3:$4)} !seen[$3","$2]++ {print node","$1}' \
  | sort -t, -k1,1n -k2,2n > "$CORES_FILE"
NCORES_TOTAL=$(wc -l < "$CORES_FILE")
[ "$NCORES_TOTAL" -ge 1 ] || { echo "ERROR: could not parse CPU topology."; exit 1; }
NCORES=$(( NCORES_TOTAL - RESERVE_CORES ))
CORES_PER_JOB=$(( NCORES / NJOBS ))
[ "$CORES_PER_JOB" -ge 1 ] || { echo "ERROR: NJOBS=$NJOBS exceeds $NCORES cores."; exit 1; }

if command -v taskset >/dev/null 2>&1; then BINDER=taskset
elif command -v numactl >/dev/null 2>&1; then BINDER=numactl
else BINDER=none; echo "NOTE: no taskset/numactl; workers unbound."; fi

echo "=============================================================="
echo " Dell G7 7500 laptop"
echo " physical cores  : $NCORES_TOTAL (using $NCORES), 1 socket"
echo " CUDA devices    : $NGPU"
[ "$NGPU" -ge 1 ] && nvidia-smi -L 2>/dev/null | sed 's/^/    /'
echo " free disk       : ${FREE_GB:-?} GB"
echo " windows at once : $NJOBS, $CORES_PER_JOB cores each"
echo " offload         : nb=$NB_ON pme=$PME_ON bonded=$BONDED_ON update=cpu"
echo " lambda range    : $LAMBDA_START to $LAMBDA_END"
echo "=============================================================="

declare -a W_CPUS
for (( w=0; w<NJOBS; w++ )); do
    W_CPUS[$w]=$(sed -n "$(( w*CORES_PER_JOB + 1 )),$(( (w+1)*CORES_PER_JOB ))p" "$CORES_FILE" | cut -d, -f2 | paste -sd,)
    echo "  worker $w -> cpus ${W_CPUS[$w]}"
done
USED=$(( NJOBS * CORES_PER_JOB ))
[ "$USED" -lt "$NCORES_TOTAL" ] && echo "  cores left free: $(sed -n "$(( USED+1 )),${NCORES_TOTAL}p" "$CORES_FILE" | cut -d, -f2 | paste -sd,)"
rm -f "$CORES_FILE"

# Verify the binder actually accepts every worker's cpu list. If it does not,
# run unbound rather than letting each worker die on its first mdrun.
if [ "$BINDER" != none ]; then
    for (( w=0; w<NJOBS; w++ )); do
        case $BINDER in
            taskset) taskset -c "${W_CPUS[$w]}" true >/dev/null 2>&1 ;;
            numactl) numactl --physcpubind="${W_CPUS[$w]}" true >/dev/null 2>&1 ;;
        esac
        if [ $? -ne 0 ]; then
            echo "NOTE: $BINDER rejected cpu list '${W_CPUS[$w]}'; running UNBOUND."
            BINDER=none
            break
        fi
    done
fi

if [ "$PLAN_ONLY" = yes ]; then echo; echo "(--plan: nothing was run)"; exit 0; fi

# ---- keep the laptop awake for the whole run -------------------------------
if [ -z "${FEP_INHIBITED:-}" ] && command -v systemd-inhibit >/dev/null 2>&1; then
    # Check it actually works before exec'ing into it. Over SSH or without a
    # session bus systemd-inhibit exists but fails, and an exec into a failing
    # command would kill the whole run.
    if systemd-inhibit --what=sleep --who=test --why=test -- true >/dev/null 2>&1; then
        echo "Blocking suspend/idle for the duration (systemd-inhibit)."
        FEP_INHIBITED=1 exec systemd-inhibit \
            --what=sleep:idle:handle-lid-switch --who="GROMACS FEP" \
            --why="FEP lambda series running" -- bash "$0" "$@"
    else
        echo "NOTE: systemd-inhibit is not usable here (no session bus?)."
        echo "      Continuing WITHOUT sleep protection. Make sure suspend is off:"
        echo "        sudo systemctl mask sleep.target suspend.target"
        echo "      and set the lid action to 'do nothing' in Settings > Power."
    fi
fi

# ---- work queue ------------------------------------------------------------
QUEUE=$(mktemp); QLOCK="$QUEUE.lock"; : > "$QLOCK"
seq "$LAMBDA_START" "$LAMBDA_END" > "$QUEUE"
trap 'rm -f "$QUEUE" "$QLOCK"' EXIT
next_lambda () {
    local v=""
    { flock 9; v=$(head -n1 "$QUEUE"); [ -n "$v" ] && sed -i '1d' "$QUEUE"; } 9>"$QLOCK"
    printf '%s' "$v"
}
done_already () { [ "$SKIP_DONE" = yes ] && [ -s "$1" ]; }
bind_run () {
    local w=$1; shift
    case $BINDER in
        taskset) taskset -c "${W_CPUS[$w]}" "$@" ;;
        numactl) numactl --physcpubind="${W_CPUS[$w]}" "$@" ;;
        *)       "$@" ;;
    esac
}
GPUARG=""; [ "$NGPU" -ge 1 ] && GPUARG="-gpu_id 0"

# EM: integrator steep is not dynamical, so only -nb can be offloaded.
# Dynamics: update stays on the CPU because the integrator is sd.
mdrun_stage () {
    local w=$1 base=$2 kind=$3 flags
    if [ "$kind" = em ]; then
        flags="-nb $NB_ON -pme cpu -bonded cpu -update cpu"
    else
        flags="-nb $NB_ON -pme $PME_ON -bonded $BONDED_ON -update cpu"
    fi
    bind_run "$w" $GMX mdrun -deffnm "$base" -ntmpi 1 -ntomp "$CORES_PER_JOB" -pin off \
        $flags $GPUARG >> mdrun.out 2>&1
}

run_worker () {
    local slot=$1 L
    while :; do
        L=$(next_lambda); [ -n "$L" ] || break
        echo "[slot $slot] lambda $L start  $(date +%H:%M:%S)"
        mkdir -p "$FREE_ENERGY/Lambda_$L"/{EM,NVT,NPT,Production_MD}

        cd "$FREE_ENERGY/Lambda_$L/EM" || return 1
        if ! done_already "min$L.gro"; then
            $GMX grompp -f "$MDP/em_steep_$L.mdp" -c "$CONF" -r "$CONF" -p "$TOP" \
                 -o "min$L.tpr" -maxwarn 2 >> grompp.out 2>&1 || return 1
            mdrun_stage "$slot" "min$L" em || return 1
        fi
        cd "$FREE_ENERGY/Lambda_$L/NVT" || return 1
        if ! done_already "nvt$L.gro"; then
            $GMX grompp -f "$MDP/nvt_$L.mdp" -c "../EM/min$L.gro" -r "../EM/min$L.gro" \
                 -p "$TOP" -o "nvt$L.tpr" -maxwarn 2 >> grompp.out 2>&1 || return 1
            mdrun_stage "$slot" "nvt$L" md || return 1
        fi
        cd "$FREE_ENERGY/Lambda_$L/NPT" || return 1
        if ! done_already "npt$L.gro"; then
            $GMX grompp -f "$MDP/npt_$L.mdp" -c "../NVT/nvt$L.gro" -r "../NVT/nvt$L.gro" \
                 -t "../NVT/nvt$L.cpt" -p "$TOP" -o "npt$L.tpr" -maxwarn 2 >> grompp.out 2>&1 || return 1
            mdrun_stage "$slot" "npt$L" md || return 1
        fi
        cd "$FREE_ENERGY/Lambda_$L/Production_MD" || return 1
        if ! done_already "md$L.gro"; then
            $GMX grompp -f "$MDP/md_$L.mdp" -c "../NPT/npt$L.gro" -r "../NPT/npt$L.gro" \
                 -t "../NPT/npt$L.cpt" -p "$TOP" -o "md$L.tpr" -maxwarn 2 >> grompp.out 2>&1 || return 1
            mdrun_stage "$slot" "md$L" md || return 1
        fi
        echo "[slot $slot] lambda $L done   $(date +%H:%M:%S)"
        cd "$FREE_ENERGY" || return 1
    done
}

pids=()
for (( s=0; s<NJOBS; s++ )); do run_worker "$s" & pids+=($!); done
fail=0; for p in "${pids[@]}"; do wait "$p" || fail=1; done
[ $fail -ne 0 ] && { echo "A worker failed. Check Lambda_*/*/mdrun.out and grompp.out."; exit 1; }

echo "All windows $LAMBDA_START-$LAMBDA_END finished."
echo "  $GMX bar -f Lambda_*/Production_MD/md*.xvg -o bar.xvg -oi barint.xvg -b 200"

# BENCHMARKING: back up MDP/, set nsteps=20000 in MDP/md_*.mdp, then time
# LAMBDA_END=1 with NJOBS=2, and LAMBDA_END=0 with NJOBS=1. Compare ns/day
# from the end of md*.log, multiplied by NJOBS. Watch for thermal throttling:
#   watch -n2 "grep MHz /proc/cpuinfo | head -4; sensors 2>/dev/null | grep -i core"
