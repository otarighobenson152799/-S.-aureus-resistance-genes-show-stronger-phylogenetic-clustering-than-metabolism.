import csv, glob, sys

amr = {}
with open('results/amrfinder_presence_absence_qc3699_bare.tsv') as f:
    r = csv.reader(f, delimiter='\t')
    hdr = next(r)
    for row in r:
        amr[row[0]] = dict(zip(hdr[1:], row[1:]))

meca_genomes = [g for g, d in amr.items() if d.get('mecA') == '1']
print("mecA-positive genomes:", len(meca_genomes))

out = open('results/meca_cds.fna', 'w')
n = 0
checked = 0
no_amr = 0
no_coords = 0
no_fna = 0
no_contig = 0

for g in meca_genomes:
    amr_files = glob.glob(f'results/amrfinder/{g}*_genomic.tsv')
    if not amr_files:
        no_amr += 1
        continue
    checked += 1
    coords = []
    with open(amr_files[0], newline='') as f:
        r = csv.reader(f, delimiter='\t')
        hdr = [h.strip() for h in next(r)]
        idx_sym = hdr.index('Element symbol') if 'Element symbol' in hdr else 5
        idx_contig, idx_start, idx_stop, idx_strand = 1, 2, 3, 4
        for row in r:
            if len(row) <= idx_sym:
                continue
            sym = row[idx_sym].strip()
            if sym == 'mecA':
                coords.append((row[idx_contig].strip(),
                               int(row[idx_start]), int(row[idx_stop]),
                               row[idx_strand].strip()))
    if not coords:
        no_coords += 1
        continue

    fna = glob.glob(f'genomes/all_3807/annotations/{g}*/*_genomic.fna')
    if not fna:
        no_fna += 1
        continue
    seqs = {}; name=None; buf=[]
    with open(fna[0]) as f:
        for line in f:
            if line.startswith('>'):
                if name: seqs[name] = ''.join(buf)
                name = line[1:].strip().split()[0]; buf = []
            else:
                buf.append(line.strip())
        if name: seqs[name] = ''.join(buf)

    for contig, start, stop, strand in coords:
        if contig not in seqs:
            no_contig += 1
            continue
        s = seqs[contig][start-1:stop]
        if strand == '-':
            s = s[::-1].translate(str.maketrans('ACGT','TGCA'))
        out.write(f'>{g}\n{s}\n')
        n += 1

out.close()
print("checked:", checked, "written:", n)
print("no_amr:", no_amr, "no_coords:", no_coords, "no_fna:", no_fna, "no_contig:", no_contig)
