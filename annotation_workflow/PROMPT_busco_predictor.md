You are taking over one self-contained task in the euk-singlem project: build and document the BUSCO gene-predictor head-to-head as a subworkflow of the annotation workflow.

Start here, in this order (do not re-explore the repo beyond what these leave open):
1. /mnt/hpccs01/home/n9985158/phd/euk-singlem/annotation_workflow/PLAN_busco_predictor.md   (the plan: design, metrics, decision rule, stages, traps; follow it)
2. /mnt/hpccs01/home/n9985158/phd/euk-singlem/AGENTS.md, then MEMORY.md, TODO.md (item P1), ARCHITECTURE.md, RUNBOOK.md (the sections on the annotation workflow), annotation_workflow/README.md
3. /mnt/hpccs01/home/n9985158/phd/PROJECTS.md (where this task sits among the user's priorities)

The task in one paragraph: the tree for the bin-chicken-euks figures needs BUSCO on ~29k more genomes, and the user does not want to rerun it later with a better predictor. Decide the BUSCO predictor (miniprot = default, MetaEuk, Augustus) with a direct test: ONE random genome per family (3,122 families) plus the Bin Chicken genomes, each run with all three predictors, scored by complete single-copy markers, pass rates, per-marker occupancy, agreement between predictors, cost, and (for genomes with a published proteome) a BUSCO-on-proteome ceiling. It must be a subworkflow of annotation_workflow (rules/busco_compare.smk, config block busco_compare:, switch --config run_busco_compare=true) with an executed notebook that keeps the tables and figures for posterity. It is NOT the annotator benchmark (introns, panels, RNA-seq truth): do not extend or wait for that.

Ground rules:
- Work on branch `annotation` in /mnt/hpccs01/home/n9985158/phd/euk-singlem. Commit often and in small pieces (terse "area: what" messages, only intended files, never outputs or rendered notebooks except as the repo already does); tests are unittest; update RUNBOOK (new step 3h), ARCHITECTURE, TODO, MEMORY, HISTORY in the same commits as the code.
- You run in a sandbox: 8 CPUs / 32 GB, no network, ~2 min tool timeout, /tmp scratch vanishes. You may do unit tests, snakemake dry runs (-n, targets BEFORE --config) and small BUSCO trials on one tiny genome (use `setsid nohup ... < /dev/null &` for anything long). You must NOT launch real Snakemake runs or big jobs: the user starts them from their own shell (alias `serpent`). Write the exact commands and expected output into RUNBOOK 3h instead.
- Check the latest logs before stating any status (see AGENTS.md "Check the latest logs first"); the notes can be stale.
- Do not guess job sizes: the pilot (stage 1) measures them; project the full cost from the pilot logs.
- Keep scope tight. If you find something worth doing that is outside the plan, add one line to TODO.md instead of doing it.

Stage 0 is yours now (see the plan's table): verify the BUSCO env (6.1.0 in metapackage_workflow/.pixi/envs/busco), the offline lineage, the exact predictor flags and what Augustus mode needs on eukaryota_odb12 with a small trial; then write config, rules, scripts, tests and the notebook builder, and dry-run the DAG with --config test_subset=true. Stop at the stage 1 gate: tell the user which commands to run (pixi install --all, then the pilot), and what to paste back. When they paste the pilot results, do stage 1b (cost projection, confirm the decision rule and Augustus coverage with the user via a question), and later stage 3 (execute the notebook, write the verdict).

Open decisions for the user (defaults are in the plan, section 6): Bin Chicken stratum size, decision-rule thresholds and compute budget, Augustus coverage if too costly, inclusion of the 263 unresolved P10K genomes. Ask them in one batched question once the pilot costs are known, not before, unless something blocks stage 0.

Report back with: what was built (files), tests run and their result, the dry-run summary (jobs planned per rule), anything in the plan that turned out wrong or unverifiable, and the commands for the user.
