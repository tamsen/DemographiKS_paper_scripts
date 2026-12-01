import os.path
import unittest
import process_wrapper


class MyDGXDataFetcher(unittest.TestCase):

    def test_fetch_demographiKS_data(self):
        run_list = [
            'EMP_Pop_50_m11d13y2026_h09m54s13'
        ]
        # 'DGKS_1p0Mig50KY_fig2_row1.v3_m11d11y2026_h15m55s19''DGKS_1p0Mig50KY_fig2_row1.v2_m11d11y2026_h15m53s19',
        #'EMP_Pop_48_m11d12y2026_h09m32s41'
        #'EMP_Pop_30_m11d03y2026_h13m14s21',
        #'EMP_Pop_36_m11d03y2026_h14m38s10'
        # 'EMP_Pop_50_m11d13y2026_h09m54s13''EMP_Pop_49_m11d13y2026_h09m54s17',
        run_collection_name = "EMP"
        me_at_remote_URL = 'tdunn@mesx_cluster'
        output_root_folder = os.path.join("/usr/scratch2/userdata2/tdunn/DemographiKS_Output")
        if False:
            output_root_folder = os.path.join("/usr/scratch2/userdata2/tdunn/DemographiKS_Output")
        else:
            output_root_folder=os.path.join("/usr/scratch2/userdata2/tdunn/DemographiKS_output",
                                        run_collection_name)



        for i in range(0,len(run_list)):
            run_name = run_list[i]
            local_output_folder = os.path.join("/home/tamsen/Data/DemographiKS_output_from_mesx",
                                               run_name)
            #local_output_folder = os.path.join("/Users/tamsen/Data/DemographiKS_output_from_mesx",
            #                                   run_name)
            self.pull_down_run_data(local_output_folder, me_at_remote_URL, output_root_folder, run_name)

        self.assertEqual(True, True)  # add assertion here

    def pull_down_run_data(self, local_output_folder, me_at_remote_URL, output_root_folder, run_name):

        demographics_folder=run_name + "/demographiKS_output"

        if not os.path.exists(local_output_folder):
            os.makedirs(local_output_folder)

        file_needed_from_demographics_folder=["*.csv","*.png", "*.used.xml"]
        file_needed_from_run_folder=["*log*", "*.used.xml","*.png","*.slim"]

        for file in file_needed_from_demographics_folder:
            remote_file = os.path.join(output_root_folder, demographics_folder, file)
            cmd1 = ['scp', '-r', me_at_remote_URL + ':' + remote_file, local_output_folder]
            print(" ".join(cmd1))
            out_string, error_string = process_wrapper.run_and_wait_with_retry(
                cmd1, local_output_folder, "Connection reset by peer", 2, 5)

        for file in file_needed_from_run_folder:
            remote_file = os.path.join(output_root_folder, run_name, file )
            cmd2 = ['scp', '-r', me_at_remote_URL + ':' + remote_file, local_output_folder]
            print(" ".join(cmd2))
            out_string, error_string = process_wrapper.run_and_wait_with_retry(
                cmd2, local_output_folder, "Connection reset by peer", 2, 5)


if __name__ == '__main__':
    unittest.main()
