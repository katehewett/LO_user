#!/bin/bash

# These exports were completed for work with Mike and Deb on rca blowdown 1/1/2026 to 11/16/2026
# 2015 - 2025

LOe=/dat2/kmhewett/LO/extract/box

python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.04.01 -1 2026.04.15 -job RCA_blowdown > april.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.04.16 -1 2026.04.30 -job RCA_blowdown > april2.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.05.01 -1 2026.05.15 -job RCA_blowdown > may.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.05.16 -1 2026.05.31 -job RCA_blowdown > may2.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.06.01 -1 2026.06.15 -job RCA_blowdown > june.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt average -0 2026.06.16 -1 2026.06.30 -job RCA_blowdown > june2.log
