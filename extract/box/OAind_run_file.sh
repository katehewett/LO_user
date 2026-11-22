#!/bin/bash

# These exports were completed for OA indicators (again) surface and bottom extractions
# 2015 - 2025

LOe=/dat2/kmhewett/LO/extract/box

python3 $LOe/extract_box_chunks.py -gtx cas7_t1_x11ab -ro 1 -lt average -0 2020.01.01 -1 2020.12.31 -job OA_indicators -surf True > surf_oa_2020.log 
python3 $LOe/extract_box_chunks.py -gtx cas7_t1_x11ab -ro 1 -lt average -0 2021.01.01 -1 2021.12.31 -job OA_indicators -surf True > surf_oa_2021.log 
python3 $LOe/extract_box_chunks.py -gtx cas7_t1_x11ab -ro 1 -lt average -0 2022.01.01 -1 2022.12.31 -job OA_indicators -surf True > surf_oa_2022.log 
python3 $LOe/extract_box_chunks.py -gtx cas7_t1_x11ab -ro 1 -lt average -0 2023.01.01 -1 2023.12.31 -job OA_indicators -surf True > surf_oa_2023.log 
python3 $LOe/extract_box_chunks.py -gtx cas7_t1_x11ab -ro 1 -lt average -0 2024.01.01 -1 2024.12.31 -job OA_indicators -surf True > surf_oa_2024.log 
python3 $LOe/extract_box_chunks.py -gtx cas7_t1_x11ab -ro 1 -lt average -0 2025.01.01 -1 2025.12.31 -job OA_indicators -surf True > surf_oa_2025.log