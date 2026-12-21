# Independent simulated holdout M

Use the exact bundle and executable hashes in the freeze. This is a new-seed replication on the existing four simulation profiles. Neither the artificial reference draws nor the read pairs are reused. It does not sample new chemistries or establish performance on all real libraries.

Create nine independent artificial references with the checked-in reference script and seed 2026122060. Use the same frozen profile settings as the J transfer test with fresh seeds 2026122061 through 2026122064, 100,000 pairs each. Verify 30,200,000 positions per library against simulator metadata before prediction. Reject missing rows, indels, mate conflicts and coordinate, origin or base mismatches. Pin inputs and truth. No training, changes to thresholds or selection after generation. No earlier sealed validation data.

Run each tool once per library in the rotating first-round order of the development leaderboard, including the staged release as a paired baseline and adding one candidate. Pin every output before scoring. Use score.rb and the published channel readers unchanged. No reruns except recovery from a documented execution failure. All comparisons are paired by library. Executable versions, argv, inputs and timing logs travel with the run. Timings are descriptive single runs on 100k pairs and do not establish throughput.

Primary criteria versus staged fqdup across four libraries combined
* More exact merges, fewer missed merges, no increase in false joins or wrong lengths.
* More correct-only positions and fewer omissions, with no increase in wrong-only positions, conflicts or retained adapter bases. Require no additional ambiguity.
* Also report every library separately and flag any increase in absolute wrong-only, conflict, false or length errors and wrong-only ppm. Do not claim a uniform win from an aggregate pass.

Rank exact fragment recovery across 21 profiles, treating the two fqdup versions separately. Show false merges, wrong lengths, substitutions, missed joins, omitted and wrong-only positions, conflicts, exclusions and adapter bases. Compare to AR3 Mott 0.01 explicitly. Compare overlaps and quality trimming policies alongside the raw table. No overall weighted score. A worse result is reported unchanged.
