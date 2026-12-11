def asFile(path) { return file(path, checkIfExists: true) }

def setInputChannel() {
    def rows = channel.fromPath(params.input).splitCsv(header: true)
    return rows.map { row -> tuple(row.ID, asFile(row.fasta), asFile(row.gfa)) }
}