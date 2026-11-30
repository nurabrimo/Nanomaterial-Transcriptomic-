# Extraction protocol: cell mechanics after nanoparticle exposure (full text)
One CSV row per distinct comparison of EXPOSED versus UNEXPOSED control cells (material x cell type x dose x time x measured region x probe/model).
Columns, in this order:
pmid,comparison_id,material,core_class,size_nm,coating,cell_type,species,cell_lineage(epithelial|endothelial|mesenchymal/fibroblast|myeloid|lymphoid|other),cell_state(adherent|suspended),dose_value,dose_unit,time_h,serum_in_exposure(yes|no|NR),method(AFM|RT-DC|other),measure(E_kPa|stiffness_pN_per_nm|other),region(whole|nucleus|cytoplasm|NR),control_mean,control_error,treated_mean,treated_error,error_type(SD|SEM|CI|NR),n_control,n_treated,n_unit(cells|experiments|NR),p_reported,direction(softer|stiffer|no_change),direction_basis(numbers|significance_text|figure_text),cytotoxic_at_this_dose(yes|no|NR),quote,location
Rules:
- Numbers only if printed in text, table or caption. Never estimate from a figure image. Otherwise leave blank and code direction from the text.
- direction = no_change when the paper reports a non-significant difference, whatever the sign of the means.
- Include null and opposite results and every dose and time reported; do not choose a "main" result.
- Only data generated in that paper; never results it cites from other papers.
- Keep reported units; flag physically implausible values in `location`.
- quote: verbatim, under 15 words. location: section/table/figure.
