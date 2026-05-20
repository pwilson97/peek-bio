# VHS tape file for peek-bio demo GIF
# Run: cd ~/Desktop/peek && vhs docs/demo.tape

Output docs/demo.gif

Set Shell "bash"
Set FontSize 15
Set Width 1300
Set Height 900
Set Theme "Catppuccin Mocha"
Set TypingSpeed 60ms
Set Padding 20

# Use a clean prompt so recording isn't polluted by system prompt artifacts
Hide
Type "export PS1='$ '"
Enter
Type "clear"
Enter
Show

# 1. ATAC narrowPeak — visual opener (sparklines, chromosome bar)
Type "peek ~/Desktop/peek_real_data/GSM5520275_ATACseq_Hnf4a_induced_rep1.narrowPeak"
Enter
Sleep 5s
Type "clear"
Enter
Sleep 300ms

# 2. DESeq2 — archetype detection + SNR pair (dense panel: 7s hold)
Type "peek ~/Desktop/peek_real_data/stress_test/deseq2_results.csv"
Enter
Sleep 7s
Type "clear"
Enter
Sleep 300ms

# 3. GWAS — archetype detection + genomic inflation lambda (dense panel: 7s hold)
Type `peek "~/Desktop/postdoc apps/EOPC_analysis/output/all_association_results.tsv"`
Enter
Sleep 7s
Type "clear"
Enter
Sleep 300ms

# 4. 10x scRNA-seq matrix — sparse format + companion file detection
Type "peek ~/Desktop/peek_real_data/filtered_gene_bc_matrices/hg19/matrix.mtx"
Enter
Sleep 5s
