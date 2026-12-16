#!/bin/bash

# These exports were completed for Marisa July 2025 to August 2026
# 2015 - 2025

LOe=/dat2/kmhewett/LO/extract/box

python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2025.07.01 -1 2025.07.31 -job VIOLA_padilla_bay_volume > july.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2025.08.01 -1 2025.08.31 -job VIOLA_padilla_bay_volume > aug.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2025.09.01 -1 2025.09.30 -job VIOLA_padilla_bay_volume > sept.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2025.10.01 -1 2025.10.31 -job VIOLA_padilla_bay_volume > oct.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2025.11.01 -1 2025.11.30 -job VIOLA_padilla_bay_volume > nov.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2025.12.01 -1 2025.12.31 -job VIOLA_padilla_bay_volume > dec.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.01.01 -1 2026.01.31 -job VIOLA_padilla_bay_volume > jan.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.02.01 -1 2026.02.28 -job VIOLA_padilla_bay_volume > feb.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.03.01 -1 2026.03.31 -job VIOLA_padilla_bay_volume > mar.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.04.01 -1 2026.04.30 -job VIOLA_padilla_bay_volume > apr.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.05.01 -1 2026.05.31 -job VIOLA_padilla_bay_volume > may.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.06.01 -1 2026.06.30 -job VIOLA_padilla_bay_volume > jun.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.07.01 -1 2026.07.31 -job VIOLA_padilla_bay_volume > july2.log