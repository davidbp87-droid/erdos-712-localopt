#!/bin/bash
set -e
cd "$(dirname "$0")"
python3 code/build_model.py
python3 code/check_optimality.py
python3 code/verify_direct.py
python3 code/negative_controls.py
echo "ALL PASS"
