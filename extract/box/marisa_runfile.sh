#!/bin/bash

# These exports were completed for Marisa July 2025 to August 2026
# 2015 - 2025

LOe=/dat2/kmhewett/LO/extract/box

python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.02.01 -1 2026.02.28 -job VIOLA_padilla_bay_volume > feb.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.03.01 -1 2026.03.31 -job VIOLA_padilla_bay_volume > mar.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.04.01 -1 2026.04.30 -job VIOLA_padilla_bay_volume > apr.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.05.01 -1 2026.05.31 -job VIOLA_padilla_bay_volume > may.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.06.01 -1 2026.06.30 -job VIOLA_padilla_bay_volume > jun.log
python3 $LOe/extract_box_chunks.py -gtx cas7_t2_x11b -ro 1 -lt hourly -0 2026.07.01 -1 2026.07.31 -job VIOLA_padilla_bay_volume > july2.log