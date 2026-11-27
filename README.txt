MATLAB code for "Breaking-Wave Energy Harvesting through Periodic Resonator Design"

All computations and plotted figures of the paper are produced by the MATLAB files in this folder. The results used in the paper are included (csv, mat, txt and pdf files in each folder), as obtained with MATLAB R2025b on a laptop with an Intel Core i9-13900H processor (14 cores) and 32 GB of RAM, Windows 11, with six computational threads; they are recreated by running the files. All random streams are seeded with rng(seed, 'twister'). Each main file is run from inside its own folder. The functions shared by the folders are stored in the folder "common", which is added to the path automatically.

1_wave_excitation
   proverbs_breaking_wave_loads.m
   Breaking-wave impact loads of Section 3. The probabilistic impact model of PROVERBS is used with the church-roof load shape, scaled to laboratory size by Froude scaling. A train of random impacts is generated, and the force spectrum used in the paper is computed. The figures of Section 3 are saved in the folder: church_roof_comparison.pdf (Fig. 3), froude_scaled_load.pdf (Fig. 4), proverbs_impact_windows.pdf (Fig. 5) and proverbs_force_spectrum.pdf (Fig. 6). The file gwk_measured_loads.pdf is not used in the paper.

2_three_dof_example
   three_resonator_example.m
   Three-resonator example of Section 4 (Fig. 7). Designs A and B, resonator 1 alone and the chain with equal masses are compared under the same impacts. The load resistance of each bimorph is optimised numerically. The six panels of Fig. 7 are saved as separate PDF files, force_spectrum.pdf (a), dispersion_curves.pdf (b), receptance_impact_face.pdf (c), power_spectral_density.pdf (d), power_and_displacement.pdf (e) and mode_shapes_design_B.pdf (f), and the results are printed in the Command Window.

3_experiments_and_model
   experimental_section.m
   Experimental results of Section 5 and the analytical model of Section 6. The original measured data in the folder "data" are read, and the following outputs are written in the folder "output":
      natural_frequencies.xlsx   Table 2 (natural frequencies and damping ratios of the hammer tests without the MFC and of the shaker tests with the MFC pair), Table 3 (harvesting tests: RMS voltage and mean power), Table 4 (natural frequencies of the tests and of the model with nominal and tuned parameters), the coupling identified for every load, the tuned parameters and the MAC matrix
      accelerance.pdf            Fig. 12
      voltage_frf.pdf            Fig. 13
      band_structure.pdf         Fig. 9
      mode_shapes.pdf            Fig. 10
      mac.pdf                    Fig. 11
      random_power.pdf           Fig. 14
      tuned_parameters.mat       alpha, k, eta and theta, which are used in folders 4 and 5
      section_numbers.txt        further numbers quoted in Sections 5 and 6 (also printed)
   The stiffness factor alpha and the spring rate k are tuned on the ten natural frequencies measured with the MFC pair on beam 1, and the efficiency eta is obtained from the measured coupling theta. The natural frequencies, damping ratios and mode shapes of the structure without the transducer are identified from the 20 roving-hammer runs in the folder "data/hammer" by modal curve fitting (a single-mode fit of the four FRFs of each run, and a least-squares fit of the mode shapes to the modal constants of all runs). They are used for comparison with the tuned model, including the MAC of the mode shapes. The measured hammer FRFs are not plotted.

   data
      H<R>.mat, C<R>.mat, X<R>.mat   Shaker tests with the MFC pair on beam 1 for the eight load resistances R = 10, 500, 1k, 2k, 3k, 4k, 5k and 10k Ohm: FRFs (accelerance at masses 1, 4 and 6 and voltage), coherences and time records (t, F, three accelerations and V).
      H1xysv001.mat                  Original export of the 10 kOhm FRFs (identical to H10k.mat).
      hammer                         Roving-hammer impact tests of the structure without the transducer: 20 runs (0-100 Hz, 0.03125 Hz resolution), one folder for each run with the analyser export of the FRFs of four accelerometers (H1xy_sv*.txt) and their coherences (Cxy_sv*.txt). The folder name gives the masses of the four accelerometers (channels 1-4 in increasing order of the mass) and, in square brackets, the mass struck by the hammer.
      FRF_Load_resistance.m          Original file used to read the measured data.

4_design
   run_wave_design.m, then fig_design.m
   Two-stage design of Section 7. The wave acts on the impact plate in front of mass 1, whose area is the same for every design, so the mean peak force (10 N) does not depend on the design variables. Stage 1: the attainable power P*(n) and the total mass of the optimised chains for n = 1 to 100; the number of resonators n_opt is the one closest to the ideal point (full power, no added mass) on the normalised power-mass curve. Stage 2: Pareto front of maximum power and minimum displacement of the impact face at n_opt, and the selected designs D1 to D3. The settings are defined before running: pop and gens for the Pareto search (default 100 and 120); ga_gens (default 50); n_list for the chain lengths (default 1 to 100); mono = true removes the steel block. One run takes about 30 minutes to a few hours. The results are saved as csv files (stage1_number_of_resonators.csv, deterministic_optimum.csv, pareto_designs.csv, selected_designs.csv) and as design_results.mat, from which fig_design.m draws the design figures in the folder "figures": number_of_resonators.pdf (Fig. 17), design_pareto.pdf (Fig. 18), pareto_limits.pdf (Fig. 19) and pareto_variables.pdf (Fig. 20). Instructions: 4_design/OPTIMISATION_INSTRUCTIONS.txt.
   export_design_numbers.m writes the numbers of Section 7 to paper_numbers.txt. design_checks.m (after run_wave_design.m) writes design_checks.txt: the selected design for PR weights 40:60 and 60:40, the selected designs with the integration extended to 500 Hz, the best common load, and the limits and static displacement of the test structure. stage1_without_steel_block.csv is Stage 1 repeated with mono = true (no steel block, run in a copy of the folder so that the main results are not overwritten).
   Order of the runs for the results of the paper: (1) mono = true in a copy of the folder, giving stage1_without_steel_block.csv; (2) run_wave_design (two passes over n); (3) reuse_stage1 = true; run_wave_design (final pass seeded with the optima without the steel block, then Stage 2); (4) reuse_stage1 = true; final_sweep = false; run_wave_design (Stage 2 only, with the archive of the feasible initial designs); (5) fig_design, export_design_numbers and design_checks.
   Every design must have its highest global mode below f_max = 100 Hz, the upper limit of the spectral integrals (design_objectives.m).
   When the Global Optimization Toolbox is available, ga (followed by fminsearch) and gamultiobj are used; otherwise, the genetic algorithms in ga_opt.m and nsga2.m are used. As genetic algorithms are random, a new run gives a very similar, but not identical, Pareto front.
   PEH_resonant_excitation_geom.m and PEH_LHS_geometry_sampling.m are the original geometry and limit files on which the design model is based.

5_peak_factor
   run_peak_study.m (results in peak_study.csv; computing time of the spectral and time-domain evaluations in computing_time.txt)
   Time-domain check of the mean power and RMS displacement formulas and the peak factors of Sections 3 and 7. The functions of folder 4 are used.

Force spectrum
   The shot-noise PSD of the impact train used in folders 2, 4 and 5 is stored in common/proverbs_psd_data.m. It is recreated by running proverbs_psd_table without output arguments (20000 Monte Carlo impacts, rng(7, 'twister')).

Order of running
   Folder 3 should be run before folders 4 and 5, since the tuned parameters are read from 3_experiments_and_model/output/tuned_parameters.mat. If this file does not exist, the tuned values given in the paper are used.

Figure files
   The figure files are named as in the folder "figures" of the LaTeX source of the paper, so that a figure produced by MATLAB can replace the old one directly. Figs. 1, 2, 8, 15 and 16 are drawings or photographs and are not produced by MATLAB.
   All text in the MATLAB figures (axis labels, tick labels, legends, titles, colour bars and annotations) uses the LaTeX interpreter.

   Fig.  File (folder "figures" in Overleaf)   MATLAB file
   3     church_roof_comparison.pdf            1_wave_excitation/proverbs_breaking_wave_loads.m
   4     froude_scaled_load.pdf                1_wave_excitation/proverbs_breaking_wave_loads.m
   5     proverbs_impact_windows.pdf           1_wave_excitation/proverbs_breaking_wave_loads.m
   6     proverbs_force_spectrum.pdf           1_wave_excitation/proverbs_breaking_wave_loads.m
   7a    force_spectrum.pdf                    2_three_dof_example/three_resonator_example.m
   7b    dispersion_curves.pdf                 2_three_dof_example/three_resonator_example.m
   7c    receptance_impact_face.pdf            2_three_dof_example/three_resonator_example.m
   7d    power_spectral_density.pdf            2_three_dof_example/three_resonator_example.m
   7e    power_and_displacement.pdf            2_three_dof_example/three_resonator_example.m
   7f    mode_shapes_design_B.pdf              2_three_dof_example/three_resonator_example.m
   9     band_structure.pdf                    3_experiments_and_model/experimental_section.m
   10    mode_shapes.pdf                       3_experiments_and_model/experimental_section.m
   11    mac.pdf                               3_experiments_and_model/experimental_section.m
   12    accelerance.pdf                       3_experiments_and_model/experimental_section.m
   13    voltage_frf.pdf                       3_experiments_and_model/experimental_section.m
   14    random_power.pdf                      3_experiments_and_model/experimental_section.m
   17    number_of_resonators.pdf              4_design/fig_design.m (after run_wave_design.m)
   18    design_pareto.pdf                     4_design/fig_design.m (after run_wave_design.m)
   19    pareto_limits.pdf                     4_design/fig_design.m (after run_wave_design.m)
   20    pareto_variables.pdf                  4_design/fig_design.m (after run_wave_design.m)
   Drawings: wave_schematic.pdf (Fig. 1), chain diagram drawn in LaTeX (Fig. 2), rig_photos.jpg (Fig. 8), framework flowchart drawn in LaTeX (Fig. 15), design_variables.pdf (Fig. 16).
   Tables 2 to 4 are written to 3_experiments_and_model/output/natural_frequencies.xlsx; the design tables to the csv files of 4_design.
