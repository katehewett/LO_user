#!/bin/bash

# These exports were completed for work with Mike and Deb on rca blowdown 1/1/2026 to 11/16/2026
# 2015 - 2025

LOe=/dat2/kmhewett/LO/extract/box

python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.10.01 -1 2026.10.15 -job RCA_blowdown > oct.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.10.16 -1 2026.10.31 -job RCA_blowdown > oct2.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.11.01 -1 2026.11.16 -job RCA_blowdown > nov.log
