# shellcheck shell=bash
# =============================================================================
# Stage donor_counts -- how many donors published single-cell studies use.
#   R/donor_counts/build_donor_counts.py
#     -> Paper_Source_Data/donor_counts.csv       (Supp. Table, panel b)
#     -> Paper_Source_Data/donor_deposit_bias.csv (the Methods bias measurement)
# Reads only the fixed snapshots in reference/donor_counts/, so this stage has
# no upstream dependency and never touches the network.
# =============================================================================
stage_main() {
  epa_init_ws
  epa_ref_dir
  epa_env EPA_REFERENCE_DIR /workspace/reference
  epa_step "donors per published study"
  epa_py R/donor_counts/build_donor_counts.py
  epa_require Paper_Source_Data/donor_counts.csv \
              Paper_Source_Data/donor_deposit_bias.csv
  epa_out donor_counts Paper_Source_Data/donor_counts.csv \
                       Paper_Source_Data/donor_deposit_bias.csv
  epa_complete
}
