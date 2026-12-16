/*
** Run parameters: set these in experiment.config.
*/
params.samplesheet_json = null
params.ultima_cram_dir = null
params.output_dir = null

/*
** Default barcode file paths.
*/
params.rt_barcode_file_default = "$workflow.projectDir/data/rt.txt"
params.ligation_barcode_file_default = "$workflow.projectDir/data/ligation_megasci.row_sorted.tsv"

/*
** Import modules after defining params.* so that
** the parameters are accessible in the modules.
*/
include {run_check_samplesheet} from './modules/run_check_samplesheet.nf'
include {make_cram2bam_json} from './modules/make_cram2bam_json.nf'
include {run_cram2bam} from './modules/run_cram2bam.nf'


/*
** Convert one cram2bam.json entry to a run_cram2bam input tuple.
*/
def run_cram2bam_closure(item) {
  def in_file = item['in_file']
  def lane_index = item['lane_index']
  def pcr7_index = item['pcr7_index']
  def pcr5_index = item['pcr5_index']
  
  return [in_file, lane_index, pcr7_index, pcr5_index]
}


/*
** Run pipeline.
*/
workflow {
  /*
  ** Check required parameters before starting any process.
  */
  ['samplesheet_json', 'ultima_cram_dir', 'output_dir'].each { name ->
    if (!params[name]) {
      error "params.${name} is not set: set it in experiment.config"
    }
  }
  if (!file(params.ultima_cram_dir).isDirectory()) {
    error "params.ultima_cram_dir is not a directory: ${params.ultima_cram_dir}"
  }

  def samplesheet_file = channel.value(file(params.samplesheet_json, checkIfExists: true))
  def ultima_cram_dir = channel.value(params.ultima_cram_dir)
  def rt_barcode_file_default = channel.value(params.rt_barcode_file_default)
  def ligation_barcode_file_default = channel.value(params.ligation_barcode_file_default)

  run_check_samplesheet(samplesheet_file)
  run_check_samplesheet.out.done_flag.set{check_done}
  make_cram2bam_json(samplesheet_file, ultima_cram_dir, check_done)
  make_cram2bam_json.out.splitJson().map{run_cram2bam_closure(it)}.set{run_cram2bam_in}
 
  run_cram2bam(run_cram2bam_in, samplesheet_file, rt_barcode_file_default, ligation_barcode_file_default)
}

