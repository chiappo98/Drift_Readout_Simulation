#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="${BUILD_DIR:-$ROOT_DIR/build}"

if (($# == 0)) || [[ ! "$1" =~ ^[0-9]+$ ]]; then
  echo "Usage: $0 <run_number> [simulation|reprocess|analysis|waveform|raw-signal|generategas|mergegas] [config.json [simulation.json]]" >&2
  exit 2
fi

RUN_NUMBER="$1"
shift
MODE="${1:-simulation}"

bash "$ROOT_DIR/setup.sh"

if (($# > 0)); then
  shift
fi

resolve_config_path() {
  if [[ "$1" = /* ]]; then
    printf '%s\n' "$1"
  else
    printf '%s/%s\n' "$ROOT_DIR" "$1"
  fi
}

backup_previous_run() {
  local results_dir="$ROOT_DIR/results"
  local backup_root="$results_dir/backup"
  local backup_path
  local timestamp
  local suffix=1
  local -a matches=()
  local -a run_files=()

  shopt -s nullglob
  matches=("$results_dir/run${RUN_NUMBER}."* "$results_dir/run${RUN_NUMBER}_"*)
  shopt -u nullglob

  for backup_path in "${matches[@]}"; do
    if [[ -f "$backup_path" ]]; then
      run_files+=("$backup_path")
    fi
  done
  ((${#run_files[@]} > 0)) || return 0

  timestamp="$(date '+%Y%m%d_%H%M%S')"
  backup_path="$backup_root/run${RUN_NUMBER}_${timestamp}"
  while [[ -e "$backup_path" ]]; do
    backup_path="$backup_root/run${RUN_NUMBER}_${timestamp}_${suffix}"
    ((suffix += 1))
  done

  mkdir -p "$backup_path"
  mv -- "${run_files[@]}" "$backup_path/"
  printf 'Backup del run %s creato in %s\n' "$RUN_NUMBER" "$backup_path"
}

case "$MODE" in
  reprocess)
    if (($# < 1 || $# > 2)) || [[ ! "$1" =~ ^[0-9]+$ ]]; then
      echo "Usage: $0 <source_run> reprocess <new_run> [config.json]" >&2
      exit 2
    fi
    NEW_RUN_NUMBER="$1"
    shift
    if [[ ! "$NEW_RUN_NUMBER" =~ ^[0-9]+$ ]] || [[ "$RUN_NUMBER" == "$NEW_RUN_NUMBER" ]]; then
      echo "Source and new run numbers must be numeric and different." >&2
      exit 2
    fi
    if (($# > 0)); then
      config_path="$(resolve_config_path "$1")"
    else
      config_path="$ROOT_DIR/config/config.json"
    fi
    cmake -S "$ROOT_DIR" -B "$BUILD_DIR"
    cmake --build "$BUILD_DIR" --target reprocess
    (cd "$BUILD_DIR" && ./reprocess "$RUN_NUMBER" "$NEW_RUN_NUMBER" "$config_path" "$ROOT_DIR/results")
    ;;
  simulation)
    if (($# > 3)); then
      echo "Usage: $0 <run_number> simulation [config.json [simulation.json]]" >&2
      exit 2
    fi
    if (($# > 0)); then shift; fi

    cmake -S "$ROOT_DIR" -B "$BUILD_DIR"
    cmake --build "$BUILD_DIR" --target drift
    mkdir -p "$ROOT_DIR/results"
    backup_previous_run

    case $# in
      0)
        (cd "$BUILD_DIR" && ./drift "$RUN_NUMBER")
        ;;
      1)
        config_path="$(resolve_config_path "$1")"
        (cd "$BUILD_DIR" && ./drift "$RUN_NUMBER" "$config_path")
        ;;
      2)
        config_path="$(resolve_config_path "$1")"
        simulation_config_path="$(resolve_config_path "$2")"
        (cd "$BUILD_DIR" && ./drift "$RUN_NUMBER" "$config_path" "$simulation_config_path")
        ;;
    esac
    ;;
  analysis)
    if (($# > 1)); then
      echo "Usage: $0 <run_number> analysis" >&2
      exit 2
    fi
    if (($# > 0)); then shift; fi
    command -v root >/dev/null 2>&1 || {
      echo "ROOT executable not found in PATH." >&2
      exit 1
    }
    (cd "$ROOT_DIR" && root -l -q "analyse_results.C(\"$RUN_NUMBER\")")
    ;;
  waveform)
    command -v python3 >/dev/null 2>&1 || {
      echo "python3 executable not found in PATH." >&2
      exit 1
    }
    waveform_file="$ROOT_DIR/results/run${RUN_NUMBER}_waveform.root"
    python3 "$ROOT_DIR/analyse_waveform.py" "$waveform_file" "$@"
    ;;
  raw-signal)
    command -v python3 >/dev/null 2>&1 || {
      echo "python3 executable not found in PATH." >&2
      exit 1
    }
    raw_signal_file="$ROOT_DIR/results/run${RUN_NUMBER}_raw_signal.root"
    python3 "$ROOT_DIR/analyse_raw_signal.py" "$raw_signal_file" "$@"
    ;;
  generategas)
    if (($# > 0)); then
      echo "Usage: $0 <run_number> generategas" >&2
      exit 2
    fi
    cmake -S "$ROOT_DIR" -B "$BUILD_DIR"
    cmake --build "$BUILD_DIR" --target generateGas
    (cd "$BUILD_DIR" && ./generateGas)
    ;;
  mergegas)
    if (($# > 1)); then
      echo "Usage: $0 <run_number> mergegas [gas_directory]" >&2
      exit 2
    fi
    gas_directory="$ROOT_DIR/gas_files"
    if (($# == 1)); then
      gas_directory="$(resolve_config_path "$1")"
    fi
    cmake -S "$ROOT_DIR" -B "$BUILD_DIR"
    cmake --build "$BUILD_DIR" --target mergeGas
    (cd "$BUILD_DIR" && ./mergeGas "$gas_directory")
    ;;
  *)
    echo "Usage: $0 <run_number> [simulation|reprocess|analysis|waveform|raw-signal|generategas|mergegas] [config.json [simulation.json]]" >&2
    exit 2
    ;;
esac