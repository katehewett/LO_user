#!/bin/bash

# These exports were completed for work with Mike and Deb on rca blowdown 1/1/2026 to 11/16/2026
# 2015 - 2025

LOe=/dat2/kmhewett/LO/extract/box

python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.06.01 -1 2026.06.15 -job RCA_blowdown > june.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.06.16 -1 2026.06.30 -job RCA_blowdown > june2.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.07.01 -1 2026.07.15 -job RCA_blowdown > july.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.07.16 -1 2026.07.31 -job RCA_blowdown > july2.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.08.01 -1 2026.08.15 -job RCA_blowdown > aug.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.08.16 -1 2026.08.31 -job RCA_blowdown > aug2.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.09.01 -1 2026.09.15 -job RCA_blowdown > sept.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.09.16 -1 2026.09.30 -job RCA_blowdown > sept2.log