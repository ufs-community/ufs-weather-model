import pytest
import numpy as np
from scripts.APICall import APICall
from scripts.Log import Log
from scripts.get_data import *

############
# FIXTURES
############

@pytest.fixture
def log(log_manager):
   """Create a Hercules Log using the log manager's repository and PR commits.

   Args:
      log_manager (LogManager): Manager providing commit metadata.

   Returns:
      Log: Current-PR log configured for Hercules.
   """
   return Log("hercules", log_manager.repo_hashes, log_manager.pr_head_commit)

@pytest.fixture
def log_PR_2882():
   """Create a Hercules Log for PR 2882 and its five previous authoritative repository commits.

   Returns:
      Log: Current-PR log with a full PR-head SHA and five historical commit SHAs.
   """
   return Log("hercules",["b1308c13977752024670d7b6847c8c38aa4a5b5b", "d2e5b36d902603f20e4d6697e200a9b0c87d4396", 
                          "4bee7518483e7c0fc2e73c6f5fad7c507962c44c", '437cf9742f852fd7639f71cbe3b1b153ada96203', 
                          '6ae4a01be30900f96699a240d91c8e357a74e331'],"4760a41a2ba012b236361d99a0248b718a06921b")

@pytest.fixture
def ursa_log():
   """Create an Ursa Log with three fake repository hashes and a PR head hash.

   Returns:
      Log: Current-PR log fixture whose machine name is normalized by Log.
   """
   return Log("urSa",["8ffeb8e3", "34khj5bh", "j34bnj3m"],"24j3m23m")

@pytest.fixture
def log_instance_results_2882_0():
   """Return parsed Hercules test measurements from the current PR head

   Returns:
      dict[str, list[int]]: ``{test_name: [runtime_minutes, memory_megabytes]}``.
   """

   tests_for_log_instance = {
      'cpld_control_p8_mixedmode_intel': [841, 2160],
      'cpld_control_gefs_intel': [1439, 3117],
      'cpld_restart_gefs_intel': [612, 2820],
      'cpld_dcp_gefs_intel': [1710, 3159],
      'cpld_mpi_gfsv17_intel': [1145, 1926],
      'cpld_control_sfs_intel': [1772, 1991],
      'cpld_debug_gfsv17_intel': [1111, 1995],
      'cpld_control_p8_intel': [603, 2267],
      'cpld_control_p8.v2.sfc_intel': [576, 2276],
      'cpld_restart_p8_intel': [398, 1965],
      'cpld_control_qr_p8_intel': [1468, 2292],
      'cpld_restart_qr_p8_intel': [268, 1841],
      'cpld_2threads_p8_intel': [587, 2389],
      'cpld_decomp_p8_intel': [572, 2256],
      'cpld_mpi_p8_intel': [946, 2150],
      'cpld_control_ciceC_p8_intel': [569, 2275],
      'cpld_control_c192_p8_intel': [1464, 2945],
      'cpld_restart_c192_p8_intel': [578, 2968],
      'cpld_control_p8_lnd_intel': [581, 2232],
      'cpld_restart_p8_lnd_intel': [345, 1920],
      'cpld_s2sa_p8_intel': [474, 2241],
      'cpld_control_noaero_p8_intel': [471, 2052],
      'cpld_control_nowave_noaero_p8_intel': [530, 2162],
      'cpld_debug_p8_intel': [730, 2290],
      'cpld_debug_noaero_p8_intel': [621, 2080],
      'cpld_control_noaero_p8_agrid_intel': [314, 2131],
      'cpld_control_p8_faster_intel': [1355, 2271],
      'cpld_control_pdlib_p8_intel': [926, 2097],
      'cpld_restart_pdlib_p8_intel': [400, 1419],
      'cpld_mpi_pdlib_p8_intel': [997, 2010],
      'cpld_control_c48_5deg_intel': [362, 3053],
      'cpld_warmstart_c48_5deg_intel': [137, 3046],
      'cpld_restart_c48_5deg_intel': [67, 2478],
      'cpld_control_c24_5deg_intel': [59, 2238],
      'cpld_warmstart_c24_5deg_intel': [121, 2241],
      'cpld_restart_c24_5deg_intel': [88, 1552],
      'cpld_control_c24_9deg_intel': [61, 2231],
      'cpld_warmstart_c24_9deg_intel': [33, 2245],
      'cpld_restart_c24_9deg_intel': [25, 1553],
      'cpld_control_c12_9deg_intel': [36, 2166],
      'cpld_warmstart_c12_9deg_intel': [27, 2158],
      'cpld_restart_c12_9deg_intel': [21, 1504],
      'cpld_debug_pdlib_p8_intel': [1357, 2068],
      'control_flake_intel': [272, 729],
      'control_CubedSphereGrid_intel': [124, 1618],
      'control_CubedSphereGrid_parallel_intel': [132, 1626],
      'control_latlon_intel': [128, 1619],
      'control_wrtGauss_netcdf_parallel_intel': [129, 1616],
      'control_c48_intel': [395, 1713],
      'control_c48.v2.sfc_intel': [354, 842],
      'control_c48_lnd_iau_intel': [400, 1704],
      'control_c192_intel': [874, 1815],
      'control_c384_intel': [830, 2034],
      'control_c384gdas_intel': [468, 1528],
      'control_stochy_intel': [86, 681],
      'control_stochy_restart_intel': [52, 556],
      'control_lndp_intel': [84, 680],
      'control_iovr4_intel': [130, 674],
      'control_iovr4_gfdlmpv3_intel': [221, 975],
      'control_iovr5_intel': [129, 676],
      'control_p8_intel': [545, 1903],
      'control_p8.v2.sfc_intel': [277, 1915],
      'control_p8_ugwpv1_intel': [214, 1903],
      'control_p8_ugwpv1_tempo_intel': [210, 1933],
      'control_p8_ugwpv1_tempo_aerosol_intel': [155, 1942],
      'control_p8_ugwpv1_tempo_aerosol_hail_intel': [166, 2437],
      'control_restart_p8_intel': [107, 1211],
      'control_noqr_p8_intel': [505, 1909],
      'control_restart_noqr_p8_intel': [123, 1216],
      'control_decomp_p8_intel': [155, 1895],
      'control_2threads_p8_intel': [177, 1990],
      'control_p8_lndp_intel': [263, 1905],
      'control_p8_rrtmgp_intel': [215, 1987],
      'control_p8_mynn_intel': [164, 1912],
      'merra2_thompson_intel': [223, 1921],
      'merra2_hf_thompson_intel': [402, 1925],
      'regional_control_intel': [479, 1197],
      'regional_restart_intel': [149, 1204],
      'regional_decomp_intel': [281, 1190],
      'regional_2threads_intel': [492, 1106],
      'regional_noquilt_intel': [508, 1510],
      'regional_netcdf_parallel_intel': [272, 1199],
      'regional_2dwrtdecomp_intel': [272, 1198],
      'regional_wofs_intel': [344, 2105],
      'control_p8_rrtmgp_rad32_intel': [326, 1957],
      'rap_control_intel': [403, 1106],
      'regional_spp_sppt_shum_skeb_intel': [504, 1416],
      'rap_decomp_intel': [228, 1062],
      'rap_2threads_intel': [521, 1184],
      'rap_restart_intel': [117, 1083],
      'rap_sfcdiff_intel': [216, 1114],
      'rap_sfcdiff_decomp_intel': [230, 1066],
      'rap_sfcdiff_restart_intel': [118, 1106],
      'hrrr_control_intel': [211, 1075],
      'hrrr_control_decomp_intel': [213, 1055],
      'hrrr_control_2threads_intel': [317, 1164],
      'hrrr_control_restart_intel': [112, 1064],
      'rrfs_v1beta_intel': [578, 1207],
      'rrfs_v1nssl_intel': [579, 2016],
      'rrfs_v1nssl_nohailnoccn_intel': [573, 2190],
      'control_csawmg_intel': [324, 1079],
      'control_ras_intel': [623, 828],
      'control_wam_intel': [598, 1685],
      'control_p8_faster_intel': [264, 1911],
      'regional_control_faster_intel': [246, 1197],
      'control_CubedSphereGrid_debug_intel': [253, 1635],
      'control_wrtGauss_netcdf_parallel_debug_intel': [114, 1642],
      'control_stochy_debug_intel': [158, 857],
      'control_lndp_debug_intel': [140, 856],
      'control_csawmg_debug_intel': [415, 1163],
      'control_ras_debug_intel': [142, 862],
      'control_diag_debug_intel': [175, 1719],
      'control_debug_p8_intel': [299, 1947],
      'regional_debug_intel': [867, 1157],
      'rap_control_debug_intel': [462, 1248],
      'hrrr_control_debug_intel': [240, 1235],
      'hrrr_gf_debug_intel': [241, 1241],
      'hrrr_c3_debug_intel': [250, 1239],
      'rap_unified_drag_suite_debug_intel': [244, 1248],
      'rap_diag_debug_intel': [558, 1319],
      'rap_cires_ugwp_debug_intel': [374, 1247],
      'rap_unified_ugwp_debug_intel': [368, 1241],
      'rap_lndp_debug_intel': [242, 1252],
      'rap_progcld_thompson_debug_intel': [570, 1251],
      'rap_noah_debug_intel': [576, 1248],
      'rap_sfcdiff_debug_intel': [245, 1243],
      'rap_noah_sfcdiff_cires_ugwp_debug_intel': [711, 1246],
      'rap_clm_lake_debug_intel': [461, 1246],
      'rap_flake_debug_intel': [245, 1245],
      'regional_spp_sppt_shum_skeb_dyn32_phy32_intel': [189, 1296],
      'rap_control_dyn32_phy32_intel': [244, 1060],
      'hrrr_control_dyn32_phy32_intel': [234, 1066],
      'rap_2threads_dyn32_phy32_intel': [219, 1085],
      'hrrr_control_2threads_dyn32_phy32_intel': [211, 1055],
      'hrrr_control_decomp_dyn32_phy32_intel': [360, 996],
      'rap_restart_dyn32_phy32_intel': [131, 1001],
      'hrrr_control_restart_dyn32_phy32_intel': [184, 984],
      'conus13km_control_intel': [149, 1515],
      'conus13km_2threads_intel': [193, 1336],
      'conus13km_decomp_intel': [151, 1550],
      'conus13km_restart_intel': [92, 1284],
      'rap_control_dyn64_phy32_intel': [259, 1115],
      'rap_control_debug_dyn32_phy32_intel': [245, 1124],
      'hrrr_control_debug_dyn32_phy32_intel': [815, 1118],
      'conus13km_debug_intel': [1114, 1567],
      'conus13km_debug_qr_intel': [1110, 1167],
      'conus13km_debug_2threads_intel': [1191, 1370],
      'conus13km_debug_decomp_intel': [1126, 1568],
      'conus13km_radar_tten_debug_intel': [1120, 1628],
      'rap_control_dyn64_phy32_debug_intel': [252, 1214],
      'hafs_regional_atm_intel': [197, 1038],
      'hafs_regional_atm_gfdlmpv3_intel': [317, 1220],
      'hafs_regional_atm_thompson_gfdlsf_intel': [217, 1292],
      'hafs_regional_atm_ocn_intel': [340, 1082],
      'hafs_regional_atm_wav_intel': [862, 1128],
      'hafs_regional_atm_ocn_wav_intel': [1010, 1150],
      'hafs_regional_1nest_atm_intel': [602, 594],
      'hafs_regional_telescopic_2nests_atm_intel': [666, 613],
      'hafs_global_1nest_atm_intel': [132, 433],
      'hafs_global_multiple_4nests_atm_intel': [644, 502],
      'hafs_regional_specified_moving_1nest_atm_intel': [183, 616],
      'hafs_regional_storm_following_1nest_atm_intel': [172, 618],
      'hafs_regional_storm_following_1nest_atm_ocn_intel': [340, 659],
      'hafs_global_storm_following_1nest_atm_intel': [52, 454],
      'hafs_regional_storm_following_1nest_atm_ocn_debug_intel': [642, 637],
      'hafs_regional_storm_following_1nest_atm_ocn_wav_intel': [1064, 731],
      'hafs_regional_storm_following_1nest_atm_ocn_wav_inline_intel': [1095, 834],
      'hafs_regional_storm_following_1nest_atm_ocn_wav_mom6_intel': [1260, 923],
      'hafs_regional_docn_intel': [301, 1089],
      'hafs_regional_docn_oisst_intel': [309, 1086],
      'hafs_regional_datm_cdeps_intel': [1002, 1340],
      'datm_cdeps_control_cfsr_intel': [167, 1863],
      'datm_cdeps_restart_cfsr_intel': [93, 1820],
      'datm_cdeps_control_gefs_intel': [133, 1115],
      'datm_cdeps_iau_gefs_intel': [136, 1120],
      'datm_cdeps_stochy_gefs_intel': [137, 1120],
      'datm_cdeps_ciceC_cfsr_intel': [145, 1869],
      'datm_cdeps_bulk_cfsr_intel': [148, 1863],
      'datm_cdeps_bulk_gefs_intel': [136, 1116],
      'datm_cdeps_mx025_cfsr_intel': [349, 1711],
      'datm_cdeps_mx025_gefs_intel': [637, 1194],
      'datm_cdeps_multiple_files_cfsr_intel': [145, 1871],
      'datm_cdeps_3072x1536_cfsr_intel': [430, 4830],
      'datm_cdeps_gfs_intel': [233, 4832],
      'datm_cdeps_debug_cfsr_intel': [325, 1782],
      'datm_cdeps_control_cfsr_faster_intel': [143, 1874],
      'datm_cdeps_lnd_gswp3_intel': [79, 334],
      'datm_cdeps_lnd_era5_intel': [37, 560],
      'datm_cdeps_lnd_era5_rst_intel': [49, 555],
      'atm_ds2s_docn_pcice_intel': [195, 2042],
      'atm_ds2s_docn_dice_intel': [329, 2060],
      'control_p8_atmlnd_intel': [397, 1889],
      'control_restart_p8_atmlnd_intel': [102, 1200],
      'control_p8_atmlnd_debug_intel': [303, 1909],
      'atmwav_control_noaero_p8_intel': [116, 1945],
      'atmaero_control_p8_intel': [260, 2015],
      'atmaero_control_p8_rad_intel': [261, 1795],
      'atmaero_control_p8_rad_micro_intel': [273, 1804],
      'regional_atmaq_intel': [833, 2938],
      'regional_atmaq_canopy_intel': [970, 2943],
      'regional_atmaq_debug_intel': [1858, 2960],
      'cpld_regional_atm_fbh_intel': [574, 1083],
      'control_c48_gnu': [462, 1584],
      'control_stochy_gnu': [159, 590],
      'control_ras_gnu': [220, 598],
      'control_p8_gnu': [233, 1551],
      'control_p8_ugwpv1_gnu': [373, 1559],
      'control_flake_gnu': [316, 634],
      'rap_control_gnu': [247, 940],
      'rap_decomp_gnu': [248, 942],
      'rap_2threads_gnu': [216, 1001],
      'rap_restart_gnu': [129, 671],
      'rap_sfcdiff_gnu': [246, 940],
      'rap_sfcdiff_decomp_gnu': [254, 942],
      'rap_sfcdiff_restart_gnu': [130, 677],
      'hrrr_control_gnu': [635, 944],
      'hrrr_control_noqr_gnu': [630, 924],
      'hrrr_control_2threads_gnu': [214, 1001],
      'hrrr_control_decomp_gnu': [612, 940],
      'hrrr_control_restart_gnu': [125, 672],
      'hrrr_control_restart_noqr_gnu': [124, 759],
      'rrfs_v1beta_gnu': [868, 937],
      'control_csawmg_gnu': [456, 842],
      'control_diag_debug_gnu': [75, 1371],
      'regional_debug_gnu': [385, 887],
      'rap_control_debug_gnu': [118, 951],
      'hrrr_control_debug_gnu': [117, 945],
      'hrrr_gf_debug_gnu': [188, 948],
      'hrrr_c3_debug_gnu': [115, 952],
      'rap_diag_debug_gnu': [127, 1037],
      'rap_noah_sfcdiff_cires_ugwp_debug_gnu': [190, 948],
      'rap_progcld_thompson_debug_gnu': [247, 951],
      'control_ras_debug_gnu': [68, 585],
      'control_stochy_debug_gnu': [77, 577],
      'control_debug_p8_gnu': [77, 1533],
      'rap_flake_debug_gnu': [114, 949],
      'rap_clm_lake_debug_gnu': [120, 952],
      'gnv1_c96_no_nest_debug_gnu': [195, 956],
      'control_wam_debug_gnu': [303, 1391],
      'control_csawmg_debug_gnu': [108, 822],
      'rap_control_dyn32_phy32_gnu': [270, 794],
      'hrrr_control_dyn32_phy32_gnu': [381, 789],
      'rap_2threads_dyn32_phy32_gnu': [231, 843],
      'hrrr_control_2threads_dyn32_phy32_gnu': [229, 833],
      'hrrr_control_decomp_dyn32_phy32_gnu': [277, 786],
      'rap_restart_dyn32_phy32_gnu': [146, 650],
      'hrrr_control_restart_dyn32_phy32_gnu': [143, 647],
      'conus13km_control_gnu': [406, 1034],
      'conus13km_2threads_gnu': [111, 1017],
      'conus13km_decomp_gnu': [245, 1038],
      'conus13km_restart_gnu': [134, 761],
      'rap_control_dyn64_phy32_gnu': [260, 820],
      'rap_control_debug_dyn32_phy32_gnu': [124, 802],
      'hrrr_control_debug_dyn32_phy32_gnu': [117, 797],
      'conus13km_debug_gnu': [509, 1050],
      'conus13km_debug_qr_gnu': [521, 776],
      'conus13km_debug_2threads_gnu': [992, 1033],
      'conus13km_debug_decomp_gnu': [547, 1059],
      'conus13km_radar_tten_debug_gnu': [1452, 1110],
      'rap_control_dyn64_phy32_debug_gnu': [123, 829],
      'cpld_control_p8_gnu': [667, 1719],
      'cpld_control_nowave_noaero_p8_gnu': [1153, 1642],
      'cpld_debug_p8_gnu': [396, 1733],
      'cpld_control_pdlib_p8_gnu': [955, 1590],
      'cpld_debug_pdlib_p8_gnu': [575, 1598],
      'datm_cdeps_control_cfsr_gnu': [164, 1605],
      'control_gfs_mpas_gnu': [35, 6405],
      'cpld_control_gfsv17_intel': [1000, 2028],
      'cpld_control_gfsv17_iau_intel': [1091, 2315],
      'cpld_restart_gfsv17_intel': [401, 1360],
      'cpld_restart_gfsv17_iau_intel': [1002, 2212],
   }

   return tests_for_log_instance

@pytest.fixture
def hercules_current_pr_data():
   """Return PR #2882 runtime and memory measurements for Hercules tests.
   The HEAD of the branch used in PR #2882 is 369cead91c98eb5c72da81ff78925250dad08903

   Returns:
      dict[str, list[int]]: ``{test_name: [runtime_minutes, memory_megabytes]}``.
   """
   sample_data = {
      'cpld_control_p8_mixedmode_intel': [841,2160],
      'cpld_control_gefs_intel': [1439,3117],
      'cpld_control_noaero_p8_agrid_intel': [314,2131],
      'control_c48_intel': [395,1713],
      'control_p8_intel': [545,1903],
      'control_restart_p8_intel': [107,1211],
      'control_c48_gnu': [462,1584],
      'control_p8_gnu': [233,1551],
      'control_debug_p8_gnu': [77,1533],
      'hrrr_control_intel': [211,1075],
      'hrrr_control_gnu': [635,944],
      'atmaero_control_p8_intel': [260,2015],
      'regional_atmaq_intel': [833,2938],
      'hafs_regional_docn_intel': [301,1089],
      'datm_cdeps_control_cfsr_intel': [167,1863],
      'datm_cdeps_control_cfsr_gnu': [164,1605]
   }

   return sample_data

@pytest.fixture
def hercules_mean_std():
   """Return expected runtime and memory statistics for Hercules sample tests.

   Returns:
      dict[str, list[float]]: ``{test_name: [runtime_mean, runtime_std,
      memory_mean, memory_std]}``.
   """
   stats = {
      'cpld_control_p8_mixedmode_intel': [525.8, 17.25572, 2161.2, 3.54401], 
      'cpld_control_gefs_intel': [1073.8, 90.64745, 3131.4, 6.18385], 
      'cpld_control_noaero_p8_agrid_intel': [261.6, 18.53213, 2128.8, 3.65513], 
      'control_c48_intel': [395.2, 2.78568, 1714.0, 1.89737], 
      'control_p8_intel': [183.8, 23.89477, 1905.0, 4.00000], 
      'control_restart_p8_intel': [107.2, 15.77847, 1210.6, 21.62036], 
      'control_c48_gnu': [471.0, 0.89443, 1583.2, 0.74833], 
      'control_p8_gnu': [233.4, 24.26190, 1546.4, 3.44093], 
      'control_debug_p8_gnu': [103.8, 32.19565, 1540.6, 11.99333], 
      'hrrr_control_intel': [209.2, 4.11825, 1084.6, 8.01499], 
      'hrrr_control_gnu': [243.0, 2.44949, 938.8, 0.97980], 
      'atmaero_control_p8_intel': [269.6, 50.51970, 2016.0, 5.25357], 
      'regional_atmaq_intel': [836.2, 19.83331, 2944.0, 3.74166], 
      'hafs_regional_docn_intel': [353.4, 68.66324, 1090.4, 9.91161], 
      'datm_cdeps_control_cfsr_intel': [145.8, 1.32665, 1865.0, 6.72309], 
      'datm_cdeps_control_cfsr_gnu': [184.4, 25.58593, 1604.8, 0.97980]
   }

   return stats


#########
# TESTS
#########

def test_init_hercules_Log(herc_log):
   """Verify machine normalization and initial state on a Log instance.

   Args:
      herc_log (Log): Fixture configured for Hercules and three commits.
   """
   log = Log("HeRcuLes", ["e30900f9", "730df864", "ca94c232"], "36361d99")
   assert herc_log.machine == log.machine
   assert herc_log.text_per_log == log.text_per_log
   assert herc_log.pr_head_commit == log.pr_head_commit
   assert herc_log.repo_commits == log.repo_commits

def test_get_pr_head(ursa_log):
   """Verify that get_pr_head() returns the configured PR-head commit.

   Args:
      ursa_log (Log): Fixture configured with a sample PR-head identifier.
   """
   assert ursa_log.get_pr_head() == "24j3m23m"

def test_get_repo_commits(ursa_log):
   """Verify that get_repo_commits() returns the configured repository commit list.

   Args:
      ursa_log (Log): Fixture configured with three sample commits.
   """
   assert ursa_log.get_repo_commits() == ["8ffeb8e3", "34khj5bh", "j34bnj3m"]

def test_fetch_log_text_w_no_commits(herc_log, caplog): 
   """Verify invalid commit input exits and records the fetch error.

   Args:
      herc_log (Log): Fixture used to exercise log fetching.
      caplog: Pytest log-capture fixture.
   """

   with pytest.raises(SystemExit) as e:
      herc_log.pr_head_commit = None
      herc_log._fetch_log_text(herc_log.pr_head_commit)
   assert e.value.code == None
   assert caplog.records[0].message == "An appropriate commit(s) was not provided."

def test_fetch_log_text_for_pr_head(log, most_recent_commits, hercules_log_texts_2882): 
   """Verify the fetched PR-head log matches its expected raw text.

   Args:
      log (Log): Log fixture whose PR head is set for this scenario.
      most_recent_commits (list[str]): Sample PR and repository commit identifiers.
      hercules_log_texts_2882 (dict[str, str]): Expected raw log text keyed by commit.
   """
   log.pr_head_commit = most_recent_commits[0]
   log._fetch_log_text([log.pr_head_commit])
   
   assert log.text_per_log[log.pr_head_commit] == hercules_log_texts_2882['4760a41a2ba012b236361d99a0248b718a06921b']

def test_fetch_log_text_for_develop(log, most_recent_commits, hercules_log_texts_2882): 
   """Verify fetched develop branch commit logs match their expected raw text.

   Args:
      log (Log): Log fixture whose repository commits are set for this scenario.
      most_recent_commits (list[str]): Sample PR and repository commit identifiers.
      hercules_log_texts_2882 (dict[str, str]): Expected raw log text keyed by commit.
   """
   log.repo_commits = most_recent_commits[1:6]
   log._fetch_log_text(log.repo_commits)

   for hash in most_recent_commits[1:6]:
      assert log.text_per_log[hash] == hercules_log_texts_2882[hash]

def test_get_log_text_for_pr_head(log, hercules_log_texts_2882):
   """Verify that requesting the PR head log returns and populates the correct information in log.text_per_log.

   Args:
      log (Log): Log fixture used to fetch the PR-head log.
      hercules_log_texts_2882 (dict[str, str]): Expected raw log text keyed by commit.
   """
   log.pr_head_commit = ['369cead91c98eb5c72da81ff78925250dad08903'] # Commit from HEAD of PR #2882
   log.get_log_text(log.pr_head_commit)
   assert log.text_per_log[log.pr_head_commit[0]] == hercules_log_texts_2882['4760a41a2ba012b236361d99a0248b718a06921b']

def test_get_log_text_for_3_commits(most_recent_commits, hercules_log_texts_2882):
   """Verify log text is fetched for three commits and matches known fixture logs.

   Args:
      most_recent_commits (list[str]): Ordered sample commit identifiers.
      hercules_log_texts_2882 (dict[str, str]): Expected raw logs keyed by commit.
   """
   log = Log("Hercules", most_recent_commits[:3], "369cead9") # Info for PR #2882
   log.get_log_text(log.repo_commits)
   for text in log.text_per_log.values():
      assert text in hercules_log_texts_2882.values()

def test_get_instance_test_data(log_PR_2882, hercules_log_texts_2882, log_instance_results_2882_0):
   """Verify a PR log is parsed into expected runtime and memory measurements.

   Args:
      log_PR_2882 (Log): PR 2882 log fixture.
      hercules_log_texts_2882 (dict[str, str]): Raw logs keyed by commit identifier.
      log_instance_results_2882_0 (dict[str, list[int]]): Expected
         ``{test: [runtime_minutes, memory_megabytes]}`` mapping.
   """
   tests_for_log_instance = log_PR_2882._get_instance_test_data(hercules_log_texts_2882[log_PR_2882.pr_head_commit])
   assert tests_for_log_instance == log_instance_results_2882_0

def test_get_current_pr_data(log_PR_2882, hercules_log_texts_2882, log_instance_results_2882_0):
   """Verify that get_current_pr_data() returns correctly parsed data for the PR head commit.

   Args:
      log_PR_2882 (Log): PR 2882 log fixture.
      hercules_log_texts_2882 (dict[str, str]): Raw logs keyed by commit identifier.
      log_instance_results_2882_0 (dict[str, list[int]]): Expected
         ``{test: [runtime_minutes, memory_megabytes]}`` mapping.
   """
   log_PR_2882.text_per_log = hercules_log_texts_2882
   pr_log_data = log_PR_2882.get_current_pr_data()
   assert pr_log_data == log_instance_results_2882_0

def test_no_current_pr_data(herc_log, caplog):
   """Verify missing PR log data exits and emits the final error message.

   Args:
      herc_log (Log): Fixture with an unavailable PR log.
      caplog: Pytest log-capture fixture.
   """
   
   with pytest.raises(SystemExit) as e:
      herc_log.get_current_pr_data()
   assert e.value.code == None
   assert caplog.records[4].message == "Cannot fetch current PR data."

def test_get_current_pr_runtime_data(log_PR_2882, hercules_current_pr_data):
   """Verify that get_current_pr_data() returns the correct runtime value for every test.

   Args:
      log_PR_2882 (Log): PR log fixture.
      hercules_current_pr_data (dict[str, list[int]]): Expected per-test
         ``[runtime_minutes, memory_megabytes]`` pairs.
   """
   log_PR_2882.current_pr_runtime_data = log_PR_2882.get_current_pr_data()
   for test in hercules_current_pr_data:
      assert log_PR_2882.current_pr_runtime_data[test][0] == hercules_current_pr_data[test][0]

   # Could change current_pr_log_data to pandas DataFrame to access by column
def test_get_current_pr_mem_data(log_PR_2882, hercules_current_pr_data):
   """Verify that get_current_pr_data() returns the correct memory value for every test.

   Args:
      log_PR_2882 (Log): PR log fixture.
      hercules_current_pr_data (dict[str, list[int]]): Expected per-test
         ``[runtime_minutes, memory_megabytes]`` pairs.
   """
   log_PR_2882.current_pr_mem_data = log_PR_2882.get_current_pr_data()
   for test in hercules_current_pr_data:
      assert log_PR_2882.current_pr_mem_data[test][1] == hercules_current_pr_data[test][1]

def test_compare_runtimes(log_PR_2882, log_instance_results_2882_0, 
                          hercules_mean_std, hercules_sample_historical_log_data):
   """Verify runtime results against known three-commit history.

   Args:
      log_PR_2882 (Log): Log object being evaluated.
      log_instance_results_2882_0 (dict[str, list[int]]): Current PR measurements.
      hercules_runtime_results (dict): Expected statuses keyed by machine then test.
      hercules_mean_std (dict[str, list[float]]): Expected per-test means and
         standard deviations, runtime values in the first two positions followed 
         by memory values in the next two positions.
      hercules_sample_historical_log_data (dict): Per-test historical runtime
         lists, one value per configured commit.
   """

   expected_runtime_results = {
               'cpld_control_p8_mixedmode_intel': '\u26a0\ufe0f',
               'cpld_control_gefs_intel': '\u26a0\ufe0f',
               'cpld_control_noaero_p8_agrid_intel': '\u26a0\ufe0f',
               'control_c48_intel': '\u2705',
               'control_p8_intel': '\u26a0\ufe0f',
               'control_restart_p8_intel': '\u2705',
               'hrrr_control_intel': '\u2705',
               'hafs_regional_docn_intel': '\u2705',
               'datm_cdeps_control_cfsr_intel': '\u26a0\ufe0f',
               'atmaero_control_p8_intel': '\u2705',
               'regional_atmaq_intel': '\u2705',
               'control_c48_gnu': '\u2705',
               'control_p8_gnu': '\u2705',
               'hrrr_control_gnu': '\u26a0\ufe0f',
               'control_debug_p8_gnu': '\u2705',
               'datm_cdeps_control_cfsr_gnu': '\u2705',
            }

   # Gather & format prerequisite data for log_PR_2882
   log_PR_2882.current_pr_log_data = log_instance_results_2882_0
   log_PR_2882.runtime_stats = {test: values[0:2] for test, values in hercules_mean_std.items()}
   # Zip together hercules_sample_historical_log_data with each value's corresponding hash (pairing required for compare_results())
   log_PR_2882.historical_runtime_data = {
      test: dict(zip(log_PR_2882.repo_commits, data["runtime"]))
      for test, data in hercules_sample_historical_log_data.items()
   }

   # Determine runtime results for log_PR_2882
   log_PR_2882.compare_runtimes()

   # Compare actual log_PR_2882 runtime results with expected results by test
   for test, value in expected_runtime_results.items(): 
      assert log_PR_2882.runtime_results[test] == value

def test_compare_mem(log_PR_2882, log_instance_results_2882_0, sample_memory_results, hercules_mean_std, hercules_sample_historical_log_data):
   """Verify memory results against known three-commit history.

   Args:
      log_PR_2882 (Log): Log object being evaluated.
      log_instance_results_2882_0 (dict[str, list[int]]): Current PR measurements.
      sample_memory_results (dict): Expected statuses keyed by machine then test.
      hercules_mean_std (dict[str, list[float]]): Per-test statistics, with memory
         mean and standard deviation in the final two positions.
      hercules_sample_historical_log_data (dict): Per-test historical memory
         lists, one value per configured commit.
   """

   # Gather & format prerequisite data for log_PR_2882
   log_PR_2882.current_pr_log_data = log_instance_results_2882_0
   log_PR_2882.mem_stats = {test: values[2:] for test, values in hercules_mean_std.items()}
   # Zip together hercules_sample_historical_log_data with each value's corresponding hash (pairing required for compare_results())
   log_PR_2882.historical_mem_data = {
         test: dict(zip(log_PR_2882.repo_commits, data["memory"]))
         for test, data in hercules_sample_historical_log_data.items()
      }
   # Determine memory results for log_PR_2882
   log_PR_2882.compare_mem()

   # Compare actual log_PR_2882 memory results with expected results by test
   expected = sample_memory_results["hercules"]
   for test, value in expected.items(): 
      assert log_PR_2882.mem_results[test] == value
