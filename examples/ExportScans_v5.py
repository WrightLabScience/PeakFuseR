#!/usr/bin/python
# need empty out and temp folders
# v5: excludes Full MS survey scans (m/z range > 1000 Da), keeps SIM windows.
# run.headers() returns OrderedDict: {filter_string: [scan_ids]}
# SIM windows span 100-200 Da; survey scans span ~1000-2000 Da.

import sys
import os
import re
from dimspy.portals.thermo_raw_portal import ThermoRaw
from dimspy.portals.txt_portal import save_peaklist_as_txt

INPUT_DIR = sys.argv[1]
SURVEY_RANGE_THRESHOLD = 1000.0  # Da; scans wider than this are excluded

def is_survey_scan(filter_str):
    m = re.search(r'\[(\d+\.\d+)-(\d+\.\d+)\]', filter_str)
    if m:
        return (float(m.group(2)) - float(m.group(1))) > SURVEY_RANGE_THRESHOLD
    return False

def main():
    for filename in os.listdir(INPUT_DIR):
        if not filename.lower().endswith(".raw"):  # skip .DS_Store etc.
            continue
        fout = os.path.join("out", filename)
        fout = os.path.splitext(fout)[0] + '.csv'
        if os.path.exists(fout):
            continue
        fout = open(fout, "w+")
        run = ThermoRaw(os.path.join(INPUT_DIR, filename))

        # Build set of survey scan IDs to exclude
        # headers() returns OrderedDict: {filter_string: [scan_ids]}
        survey_scan_ids = set()
        for filter_str, scan_ids in run.headers().items():
            if is_survey_scan(filter_str):
                survey_scan_ids.update(scan_ids)

        max_range = len(run.scan_ids()) + 1
        first_written = False
        for h in range(1, max_range):
            if h in survey_scan_ids:
                continue
            fi = os.path.join("temp", filename + str(h))
            try:
                save_peaklist_as_txt(run.peaklist(h, function_noise = "noise_packets"), fi)
            except:
                continue
            f = open(fi)
            if not first_written:
                for line in f:
                    fout.write(line)
                first_written = True
            else:
                f.readline()
                fout.write('\n')
                for line in f:
                    fout.write(line)
            f.close()
            os.remove(fi)
        fout.close()

if __name__ == '__main__':
    main()
