export interface Manifest {
  schema_version: number;
  title: string;
  is_demo: boolean;
  n_cells: number;
  n_genes: number;
  condition_counts: Record<string, number>;
  embedding: { name: string; file: string; dtype: string; shape: [number, number]; order: string };
  cells_file: string;
  genes_file: string;
  expression: {
    source_layer: string;
    quantization: 'detected-positive' | 'pooled-all';
    scope: string;
    dtype: string;
    genes_per_chunk: number;
    missing_code: number;
  };
  sampling: { seed: number; strategy: string };
  provenance: { source: string; umap_key: string; normalization: string };
}

export interface Cell {
  cell_id: string;
  original_cell_id: string | null;
  condition: string;
  sample_id: string | null;
  age_weeks: number | null;
  sex: string | null;
  tissue: string | null;
  gse_id: string | null;
  technology: string | null;
  cell_type: string | null;
  cluster: string | null;
  genotype: string | null;
}

export interface Gene {
  gene_id: string;
  symbol: string;
  detected_fraction: number | null;
  mean_input: number | null;
  /** variance of the (unquantised) input expression over the displayed cells; optional in older exports */
  var_input?: number | null;
  bin_min: (number | null)[];
  chunk: string;
  index: number;
}

export interface Dataset {
  baseUrl: string;
  manifest: Manifest;
  cells: Cell[];
  genes: Gene[];
  /** Raw embedding coordinates, [x0,y0,x1,y1,...]. */
  xy: Float32Array;
}

export const MISSING = 15;
export const CATEGORICAL_FIELDS = [
  'condition', 'cell_type', 'cluster', 'sample_id', 'sex', 'tissue', 'genotype', 'gse_id', 'technology',
] as const;
export type CatField = (typeof CATEGORICAL_FIELDS)[number];
export const FIELD_LABELS: Record<string, string> = {
  condition: 'Condition (WT/AD)', cell_type: 'Cell type', cluster: 'Cluster', sample_id: 'Sample ID', sex: 'Sex',
  tissue: 'Tissue', genotype: 'Genotype / model', gse_id: 'Study (GSE)', technology: 'Technology',
  age_weeks: 'Age (weeks)',
};
