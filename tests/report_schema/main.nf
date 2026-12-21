include { REPORT_SCHEMA } from '../../modules/local/report_schema/main'
include { REPORT } from './fixture'

workflow {
    REPORT()
    if (params.report_schema in ['both', 'v2']) {
        REPORT_SCHEMA(REPORT.out.report, file("$projectDir/../../bin/report_schema.py"), 'fastq')
    }
}
