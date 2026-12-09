#!/bin/bash

# These exports were completed for work with Mike and Deb on rca blowdown 1/1/2026 to 11/16/2026
# 2015 - 2025

LOe=/dat2/kmhewett/LO/extract/box

python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.01.01 -1 2026.01.15 -job RCA_blowdown > jan.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.01.16 -1 2026.01.31 -job RCA_blowdown > jan2.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.02.01 -1 2026.02.15 -job RCA_blowdown > feb.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.02.16 -1 2026.02.28 -job RCA_blowdown > feb2.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.03.01 -1 2026.03.15 -job RCA_blowdown > march.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.03.16 -1 2026.03.31 -job RCA_blowdown > march2.log
