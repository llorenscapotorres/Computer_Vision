import glob
import SimpleITK as sitk
import numpy as np
from Fight_Lung_Cancer.src.dsets import Ct

ct_scan = Ct('1.3.6.1.4.1.14519.5.2.1.6279.6001.105756658031515062000744821260')

ct_chunk, center_irc = ct_scan.getRawCandidate()

print("ct_chunk: {}".format(ct_chunk))
print("\ncenter_irc: {}".format(center_irc))