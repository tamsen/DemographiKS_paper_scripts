import os
import unittest
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt

from figure_generation.histogram_plotter import read_Ks_csv
from figure_generation.ks_plot_only_aggregations import make_Ks_plot_with_subplots
from figure_generation.ks_with_Tc_plot_aggregations import make_Tc_Ks_fig_with_subplots
from modeling import ks_parsers, birth_and_death_with_escape, rms_diffs_dgks_vs_empirical

class TestKsMultipleChr(unittest.TestCase):


    def test_Ks_verify_stable_state(self):

        demographiKS_out_path = '/home/tamsen/Data/DemographiKS_output_from_mesx/WGD_bottleneck_then_expansion'
        specks_out_path = '/home/tamsen/Data/DemographiKS_output_from_mesx/KS_vs_RC/save_Ne_1K'

        run_list_name = "Ks_for_steady_state"
        demographics_run_list = [False,
                                 'EMP_Pop_25_m07d08y2026_h11m17s37', 'EMP_Pop_26_m07d08y2026_h11m17s39',
                                 'EMP_Pop_29_m11d03y2026_h13m14s24', 'EMP_Pop_29_m11d09y2026_h09m51s23']
        #                         'EMP_Pop_29_m11d03y2026_h13m14s24', 'EMP_Pop_30_m11d03y2026_h13m14s21']

        #EMP_Pop_37_m11d04y2026_h12m39s42
        #EMP_Pop_39_m11d04y2026_h12m39s31

        specks_TE5_run_list = [False, False, False, False, False,False, False]

        #bin_sizes_Tc = [200, 200, 200, 200, 200, 200, 200]
        #bin_sizes_Ks = [0.002, 0.002, 0.002,0.002, 0.002, 0.002, 0.002]
        xmax_Ks = [0.5 for f in demographics_run_list] #[0.025, 0.025, 0.025, 0.025, 0.025]  # 0.001  # max(demographiKS_ks_results)
        bin_sizes_Ks = [xmax_Ks_i / 40.0 for xmax_Ks_i in xmax_Ks]
        xmax_Tc = [30000 for f in demographics_run_list]
        #ymax_KS = [160 for f in demographics_run_list]
        ymax_KS = [150 for f in demographics_run_list]
        #ymax_Tc = [100 for f in demographics_run_list]
        ymax_Tc = [150 for f in demographics_run_list]
        bin_sizes_Tc = [xmax_Tc_i / 40.0 for xmax_Tc_i in xmax_Tc]
        # since mutation rate is 1.0e-5
        # we multiply by 1/1.2 since thats syn / total mut rate

        show_KS_predictions = [False, False, False]
        suptitle = "DGKS\n"
        include_annotation = False
        plot_title_lamda = lambda config: Path(config.output_folder_root).name
        plots_to_show_legend = [1, 2, 3, 4, 5]
        make_Tc_Ks_fig_with_subplots(bin_sizes_Ks, bin_sizes_Tc,
                                     demographiKS_out_path, demographics_run_list, run_list_name,
                                     specks_TE5_run_list, specks_out_path,
                                     xmax_Ks, xmax_Tc, ymax_KS, ymax_Tc,
                                     suptitle, show_KS_predictions, include_annotation,
                                     plots_to_show_legend,
                                     plot_title_lamda)

        self.assertEqual(True, True)  # add assertion here


    def test_Pop_Ks_for_bottleneck_and_expansion_effects(self):

            demographiKS_out_path = '/home/tamsen/Data/DemographiKS_output_from_mesx/WGD_bottleneck_then_expansion'
            truth_out_path = '/home/tamsen/Data/DemographiKS_output_from_mesx/EmpiricalDataTesting_2/Poplar/Truth'
            leaf_to_leaf_Ks = 2.0
            include_selection = False#True
            include_homEx = False#True

            #RC lower than theoretical
            full_results = ['EMP_Pop_25_m07d08y2026_h11m17s37', 'EMP_Pop_26_m07d08y2026_h11m17s39']

            #RC in agreement with theoretical
            full_results = ['EMP_Pop_27_m11d03y2026_h13m10s54', 'EMP_Pop_28_m11d03y2026_h13m10s55']

            #model rescue by bottleneck
            full_results =[  'EMP_Pop_50_m11d13y2026_h09m54s13']
            #'EMP_Pop_49_m11d13y2026_h09m54s17',]
            #           'EMP_Pop_48_m11d12y2026_h09m32s41'
            #'EMP_Pop_50_m11d13y2026_h09m54s13'
            #'EMP_Pop_29_m11d10y2026_h15m54s31',
            #'EMP_Pop_43_m11d10y2026_h15m54s38'
            #'EMP_Pop_37_m11d09y2026_h09m51s06',
            #'EMP_Pop_29_m11d09y2026_h09m51s23'
            #, 'EMP_Pop_30_m11d03y2026_h13m14s21']

            if include_homEx:
                species_for_plot_title = full_results
            else:
                species_for_plot_title = [full_results[0]]

            species_for_plot_title_str = "_".join(species_for_plot_title)
            # species_for_plot_title = 'EMP_Pop_07_and_half_11'
            out_png = os.path.join(demographiKS_out_path, species_for_plot_title_str + '_final_poplar_after_fix.png')
            real_full_path = os.path.join(truth_out_path, 'poplar.ks.tsv')
            real_ks_results = ks_parsers.parse_external_ksfile(real_full_path)

            demographiKS_ks_results = []
            for sim_run in species_for_plot_title:
                sim_full_path = os.path.join(demographiKS_out_path,
                                             sim_run,
                                             'allotetraploid_bottleneck.csv')
                run_results = read_Ks_csv(sim_full_path, False)
                run_results = [k * leaf_to_leaf_Ks for k in run_results]
                demographiKS_ks_results = demographiKS_ks_results + run_results

            print("Num genes w/out maintained SSEs: " + str(len(demographiKS_ks_results)))
            if include_selection:
                seed = 44
                fraction_needed = 1.0
                demographiKS_ks_results = rms_diffs_dgks_vs_empirical.add_selection(demographiKS_ks_results,
                                                        fraction_needed, seed)

            print("Num paralogs in final genome: " + str(len(demographiKS_ks_results)))
            bin_size = 0.01
            max_Ks = 0.9
            bins = np.arange(bin_size, max_Ks + 0.1, bin_size)
            hist_ys_real, bins_real, patches = plt.hist(real_ks_results, bins=bins, facecolor='b', alpha=0.25,
                                                        density=True)

            hist_ys_sim, bins_sim, patches = plt.hist(demographiKS_ks_results, bins=bins, facecolor='b', alpha=0.25,
                                                      density=True)

            hist_ys_1 = [hist_ys_real, bins_real]
            hist_ys_2 = [hist_ys_sim, bins_sim]
            list_of_hist_data = [hist_ys_1, hist_ys_2]

            rms_diffs_dgks_vs_empirical.overlay_differences_in_curves(species_for_plot_title, list_of_hist_data,
                                                                                              include_selection, include_homEx, out_png)

            self.assertEqual(True, True)  # add assertion here


    def test_Mays_Ks_for_bottleneck_and_expansion_effects(self):

                demographiKS_out_path = '/home/tamsen/Data/DemographiKS_output_from_mesx/WGD_bottleneck_then_expansion'
                truth_out_path = '/home/tamsen/Data/DemographiKS_output_from_mesx/EmpiricalDataTesting_2/Maize/Truth'
                leaf_to_leaf_Ks = 2.0
                include_selection = True
                include_homEx = True

                #RC lower than theoretical
                #full_results = ['EMP_Mays_79_m07d13y2026_h10m40s11','EMP_Mays_80_m07d13y2026_h10m40s15']

                #RC in agreement with theoretical
                #full_results = ['EMP_Mays_83_m11d03y2026_h14m57s00','EMP_Mays_84_m11d03y2026_h14m56s56']

                full_results = ['EMP_Mays_85_m11d03y2026_h14m59s30','EMP_Mays_86_m11d03y2026_h14m59s27']

                if include_homEx:
                    species_for_plot_title = full_results
                else:
                    species_for_plot_title = [full_results[0]]

                species_for_plot_title_str = "_".join(species_for_plot_title)
                # species_for_plot_title = 'EMP_Pop_07_and_half_11'
                out_png = os.path.join(demographiKS_out_path, species_for_plot_title_str + '_final_mays_v2.png')
                real_full_path = os.path.join(truth_out_path, 'mays.ks.tsv')
                real_ks_results = ks_parsers.parse_external_ksfile(real_full_path)

                demographiKS_ks_results = []
                for sim_run in species_for_plot_title:
                    sim_full_path = os.path.join(demographiKS_out_path,
                                                 sim_run,
                                                 'allotetraploid_bottleneck.csv')
                    run_results = read_Ks_csv(sim_full_path, False)
                    run_results = [k * leaf_to_leaf_Ks for k in run_results]
                    demographiKS_ks_results = demographiKS_ks_results + run_results

                print("Num genes w/out maintained SSEs: " + str(len(demographiKS_ks_results)))
                if include_selection:
                    seed = 44
                    fraction_needed = 4.0
                    demographiKS_ks_results = rms_diffs_dgks_vs_empirical.add_selection(demographiKS_ks_results,
                                                            fraction_needed, seed)

                print("Num paralogs in final genome: " + str(len(demographiKS_ks_results)))
                bin_size = 0.01
                max_Ks = 0.9
                bins = np.arange(bin_size, max_Ks + 0.1, bin_size)
                hist_ys_real, bins_real, patches = plt.hist(real_ks_results, bins=bins, facecolor='b', alpha=0.25,
                                                            density=True)

                hist_ys_sim, bins_sim, patches = plt.hist(demographiKS_ks_results, bins=bins, facecolor='b', alpha=0.25,
                                                          density=True)

                hist_ys_1 = [hist_ys_real, bins_real]
                hist_ys_2 = [hist_ys_sim, bins_sim]
                list_of_hist_data = [hist_ys_1, hist_ys_2]

                rms_diffs_dgks_vs_empirical.overlay_differences_in_curves(species_for_plot_title, list_of_hist_data,
                                                                                                  include_selection, include_homEx, out_png)

                self.assertEqual(True, True)  # add assertion here


if __name__ == '__main__':
    unittest.main()
