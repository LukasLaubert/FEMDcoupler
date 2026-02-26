#!/bin/bash
python3 FEMDcoupler_run.py "$@"
if [ $? -ne 0 ]; then
    read -p "Press Enter to exit."
fi