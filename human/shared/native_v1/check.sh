#!/bin/bash
cd "$(dirname "$0")"
tmux has-session -t '=human302569_native' 2>/dev/null && echo 'tmux active' || echo 'tmux absent or inaccessible'
tail -15 native.log 2>/dev/null
du -sh refdata* SRR* GSM* 2>/dev/null
df -h .
