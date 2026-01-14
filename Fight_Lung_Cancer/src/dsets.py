from collections import namedtuple
from pathlib import Path
import functools
import os
import glob
import csv
import SimpleITK as sitk
import numpy as np
from Fight_Lung_Cancer.src.utils import XyzTuple, xyz2irc

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / ".." / "data"

CandidateInfoTuple = namedtuple(
    'CandidateInfoTuple',
    'isNodule_bool, diameter_mm, series_uid, center_xyz'
)

class Ct:
    def __init__(self, series_uid):
        mhd_path = glob.glob(
            'Fight_Lung_Cancer\data\subset*\{}.mhd'.format(series_uid)
        )[0]

        ct_mhd = sitk.ReadImage(mhd_path)
        ct_a = np.array(sitk.GetArrayFromImage(ct_mhd), dtype=np.float32)
        ct_a.clip(-1000, 1000, ct_a)

        self.series_uid = series_uid
        self.hu_a = ct_a
        self.origin_xyz = XyzTuple(*ct_mhd.GetOrigin())
        self.vxSize_xyz = XyzTuple(*ct_mhd.GetSpacing())
        self.direction_a = np.array(ct_mhd.GetDirection()).reshape(3, 3)
    
    def getRawCandidate(self, center_xyz, width_irc):
        """
        Returns a cubic chunk of CT, as well as the center of the candidate converted to 
        array coordinates
        
        :param center_xyz: Center expressed in the patient coordinate system (X, Y, Z)
        :param width_irc: The width in voxels
        """
        center_irc = xyz2irc(
            center_xyz,
            self.origin_xyz,
            self.vxSize_xyz,
            self.direction_a
        )

        slice_list = []
        for axis, center_val in enumerate(center_irc):
            start_ndx = int(round(center_val - width_irc[axis]/2))
            end_ndx = int(start_ndx + width_irc[axis])
            slice_list.append(slice(start_ndx, end_ndx))
        
        ct_chunk = self.hu_a[tuple(slice_list)]

        return ct_chunk, center_irc

@functools.lru_cache(1)
def getCandidateInfoList(requireOnDisk_bool=True):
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

            if series_uid not in presentOnDisk_set and requireOnDisk_bool:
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
    
    # we have all of the actual nodule samples starting with the largest first, followed by all of the non-nodule samples
    candidateInfo_list.sort(key=lambda x: x.diameter_mm, reverse=True)
    return candidateInfo_list

candidateInfo_list = getCandidateInfoList()