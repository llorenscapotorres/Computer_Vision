import glob
import csv
from pathlib import Path
import os
from collections import namedtuple

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / ".." / "data"

CandidateInfoTuple = namedtuple(
    'CandidateInfoTuple',
    'isNodule_bool, diameter_mm, series_uid, center_xyz'
)

mhd_list = glob.glob('Fight_Lung_Cancer\data\subset*\*.mhd')
presentOnDisk_set = {
    os.path.split(p)[-1][:-4] for p in mhd_list
}

diamter_dict = {}
with open((DATA_DIR / "annotations.csv"), "r") as f:
    for row in list(csv.reader(f))[1:]:
        series_uid = row[0]
        annotationCenter_xyz = tuple([float(x) for x in row[1:4]])
        annotationDiameter_mm = float(row[4])

        diamter_dict.setdefault(series_uid, []).append(
            (annotationCenter_xyz, annotationDiameter_mm)
        )

candidateInfo_list = []
with open((DATA_DIR / "candidates.csv"), "r") as f:
    for row in list(csv.reader(f))[1:]:
        series_uid = row[0]

        if series_uid not in presentOnDisk_set:
            continue

        isNodule_bool = bool(int(row[4]))
        candidateCenter_xyz = tuple([float(x) for x in row[1:4]])

        candidateDiameter_mm = 0.0
        for annotation_tup in diamter_dict.get(series_uid, []):
            annotationCenter_xyz, annotationDiameter_mm = annotation_tup
            for i in range(3):
                delta_mm = abs(candidateCenter_xyz[i] - annotationCenter_xyz[i])
                """
                Divides the diameter by 2 to get the radius, and divides the radius by 2 to require that
                the two nodule center points not be too far apart relative to the size of the nodule.
                This results in a bounding-box check, not a true distance check.
                """
                if delta_mm > annotationDiameter_mm / 4:
                    break
            else:
                candidateDiameter_mm = annotationDiameter_mm
                break
        
        candidateInfo_list.append(CandidateInfoTuple(
            isNodule_bool,
            candidateDiameter_mm,
            series_uid,
            candidateCenter_xyz
        ))

candidateInfo_list.sort(key=lambda x: x.diameter_mm, reverse=True)
print(candidateInfo_list[0])