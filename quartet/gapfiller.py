#!/usr/bin/env python3
# Last modified: V1.3.2

import sys
import argparse
import subprocess
import os
import re
import logging
from . import util

logger = logging.getLogger(__name__)

### MAIN PROGRAM ###
def GapFiller(draftgenomefile, gapclosercontigfilelist, flanking, minalignmentlength2, minalignmentidentity2, 
              maxfillinglen, prefix, threads, minimapoption, overwrite, 
              enablejoin, joinonly, joinminoverlap, joinminidentity, noplot, aligner):

    # get gap's flanking seq
    logger.info('Getting gaps flanking sequence...')
    draftgenomedict = util.readFastaAsDict(draftgenomefile)
    flankingdict = {}
    gapdict = {}
    gapcomponentdict = {}
    for sid, seq in draftgenomedict.items():
        if 'N'*100 in seq:
            i = 1
            gapsitelist = [r.span() for r in re.finditer(r'N+', seq)]
            prev_gap_end = 0
            for gapsite in gapsitelist:
                start = max(gapsite[0] - flanking, 0)
                end = min(gapsite[1] + flanking, len(seq))
                leftseq = seq[start:gapsite[0]]
                rightseq = seq[gapsite[1]:end]
                if 'N'*100 in leftseq or 'N'*100 in rightseq:
                    logger.warning(f'Flanking sequence of gap {sid}.{i} contains another gap. '+
                                   'This indicates two gaps are too close and a very small contig is placed in between.')
                else:
                    flankingdict[f'{sid}.{i}.L'] = seq[start:gapsite[0]]
                    flankingdict[f'{sid}.{i}.R'] = seq[gapsite[1]:end]
                gapdict[f'{sid}.{i}'] = seq[gapsite[0]:gapsite[1]]
                left_component_start = prev_gap_end + 1
                left_component_end = gapsite[0]
                right_component_start = gapsite[1] + 1
                if i < len(gapsitelist):
                    right_component_end = gapsitelist[i][0]
                else:
                    right_component_end = len(seq)
                gapcomponentdict[f'{sid}.{i}'] = {
                    'left_seq': seq[left_component_start-1:left_component_end],
                    'right_seq': seq[right_component_start-1:right_component_end],
                    'left_range': (left_component_start, left_component_end),
                    'right_range': (right_component_start, right_component_end),
                }
                prev_gap_end = gapsite[1]
                i += 1
    if flankingdict == {}:
        logger.error('Input genome does not have valid gap.')
        sys.exit(1)
    subprocess.run(f'mkdir tmp', stdout=subprocess.PIPE, stderr=subprocess.PIPE, shell=True)
    flankingfastafile = f'tmp/{prefix}.gap.flanking.fasta'
    with open(flankingfastafile, 'w') as f:
        for sid, seq in flankingdict.items():
            f.write(f'>{sid}\n{seq}\n')
    del draftgenomedict
    
    # process gapfilling file(s)
    gapcloserdict = {}
    for gapfillfile in gapclosercontigfilelist:
        gapfiller = os.path.basename(gapfillfile)
        logger.info(f'gapfilling with {gapfiller}...')
        gapfillfasta = util.readFastaAsDict(gapfillfile)
        
        # If gapfiller itself has gap, split it
        gapfilldict = {}
        needsplit = False
        for sid, seq in gapfillfasta.items():
            if 'N'*100 in seq:
                needsplit = True
                i = 1
                for tig in re.split(r'N{100,}', seq):
                    gapfilldict[f'{sid}_tig{i}'] = tig
                    i += 1
            else:
                gapfilldict[sid] = seq
        if needsplit:
            logger.info(f'Gaps found in {gapfiller}. Split it to contigs.')
            gapfillfile = f'tmp/{gapfiller}.splitcontig.fasta'
            with open(gapfillfile, 'w') as c:
                for tigid, seq in gapfilldict.items():
                    c.write(f'>{tigid}\n{seq}\n')
            gapfillfasta = gapfilldict

        # reduce memory 
        with open(f'tmp/{prefix}.gapfillfasta.fasta', 'w') as tmpgapfillfasta:
            for sid, seq in gapfillfasta.items():
                tmpgapfillfasta.write(f'>{sid}\n{seq}\n')
        del gapfillfasta
        del gapfilldict

        pafgapfillfile = util.minimap(gapfillfile, flankingfastafile, prefix, f'flank_map_{gapfiller}', minimapoption, False, overwrite, aligner)

        allalignment = []
        with open(pafgapfillfile, 'r') as paf:
            for line in paf:
                if len(line.split()) < 11:
                    continue
                qryid, qrylen, qrystart, qryend, strand, refid, reflen, refstart, refend, match, alignlen = line.split()[:11]
                if int(alignlen) >= minalignmentlength2 and int(match) / int(alignlen) >= minalignmentidentity2:
                    allalignment.append({'qryid': qryid, 'qrylen': int(qrylen), 'qrystart': int(qrystart) + 1, 'qryend': int(qryend), 'strand': strand, 
                                         'refid': refid, 'reflen': int(reflen), 'refstart': int(refstart) + 1, 'refend': int(refend), 
                                         'match': int(match), 'alignlen': int(alignlen), 'identity': int(match) / int(alignlen),
                                         'gapid': '.'.join(qryid.split('.')[:-1]), 'LR': qryid.split('.')[-1]})
        if allalignment == []:
            logger.info(f'No alignment for this file.')
            continue
        
        # process each gap
        logger.info(f'Analysising Alignments...')
        gapfillfasta = util.readFastaAsDict(f'tmp/{prefix}.gapfillfasta.fasta')
        for gapid in gapdict:
            Leftanchor = [aln for aln in allalignment if aln['gapid'] == gapid and aln['LR'] == 'L']
            Rightanchor = [aln for aln in allalignment if aln['gapid'] == gapid and aln['LR'] == 'R']
            if Leftanchor == [] or Rightanchor == []:
                continue
            # score each pair
            anchorpair = [(Laln, Raln) for Laln in Leftanchor for Raln in Rightanchor if Laln['refid'] == Raln['refid'] and Laln['strand'] == Raln['strand']]
            if anchorpair == []:
                continue
            for Laln, Raln in anchorpair:
                if Laln['strand'] == '-':
                    Laln, Raln = Raln, Laln
                if Laln['refend'] < Raln['refstart'] and joinonly != True:
                    # fill score: length-weighted identity in [0, 1]
                    totalmatch = Laln['match'] + Raln['match']
                    if totalmatch > 0:
                        score = (Laln['identity'] * Laln['match'] + Raln['identity'] * Raln['match']) / totalmatch
                    else:
                        score = 0.0
                    existing = gapcloserdict.get(gapid)
                    # fill always override join
                    if existing is not None and existing.get('type', 'fill') == 'fill' and score <= existing.get('score', 0):
                        continue
                    fillstart = Laln['refend'] + Laln['qrylen'] - Laln['qryend'] + 1
                    fillend = Raln['refstart'] - Raln['qrystart']
                    fillseq = gapfillfasta[Laln['refid']][fillstart-1:fillend]
                    if len(fillseq) > maxfillinglen or fillseq == '':
                        continue
                    gapcloserdict[gapid] = {'sid': f'{gapfillfile}@{Laln["refid"]}', 'range': f'{fillstart}-{fillend}',
                                            'seq': fillseq if Laln['strand'] == '+' else util.reversedseq(fillseq), 'strand': Laln['strand'], 
                                            'score': score, 'type': 'fill'}
                elif Laln['refend'] >= Raln['refstart'] and enablejoin == True:
                    existing = gapcloserdict.get(gapid)
                    # join never overrides fill
                    if existing is not None and existing.get('type', 'fill') == 'fill':
                        continue
                    componentinfo = gapcomponentdict.get(gapid)
                    if componentinfo == None:
                        continue
                    min_overlap = min(joinminoverlap, len(componentinfo['left_seq']), len(componentinfo['right_seq']))

                    left_seq = componentinfo['left_seq']
                    right_seq = componentinfo['right_seq']
                    min_identity = joinminidentity
                    min_overlap = min_overlap
                    max_check_len = flanking
                    
                    left_check = left_seq[-max_check_len:] if len(left_seq) > max_check_len else left_seq
                    right_check = right_seq[:max_check_len] if len(right_seq) > max_check_len else right_seq
                    max_overlap = min(len(left_check), len(right_check))
                    
                    if max_overlap == 0:
                        continue
                    else:
                        min_overlap = max(1, min(min_overlap, max_overlap))
                        
                        for overlap_len in range(max_overlap, 0, -1):
                            left_overlap = left_check[-overlap_len:]
                            right_overlap = right_check[:overlap_len]
                            match_count = sum(1 for left_base, right_base in zip(left_overlap, right_overlap) if left_base == right_base)
                            overlap_identity = match_count / overlap_len
                            
                            if overlap_len >= min_overlap and overlap_identity >= min_identity:
                                # join score: matched bases normalized by checked flank length, in [0, 1]
                                score = match_count / max_check_len
                                if existing is None or score > existing.get('score', 0):
                                    gapcloserdict[gapid] = {'sid': f'{gapfillfile}@{Laln["refid"]}', 'range': overlap_len,
                                                            'seq': '', 'strand': Laln['strand'], 
                                                            'score': score, 'type': 'join'}
                                break
    
    logger.info(f'All files processed.')
    if gapcloserdict == {}:
        logger.error(f'No gap can be closed.')
        sys.exit(1)

    # make detail
    logger.info(f'Generating filled fasta file and statistics...')
    filldetailfile = f'{prefix}.genome.filled.detail'
    with open(filldetailfile, 'w') as de:
        totalfilledlen = sum([len(gapcloserdict[x]['seq']) for x in gapcloserdict])
        de.write(f'# Gap Closed: {len(gapcloserdict)}\n# Total Filled length: {totalfilledlen}\n# Gap Remains: {len(gapdict)-len(gapcloserdict)}\n')
        de.write('# Seqid\tGap_identifier\tStatus\tCloserTigID\tCloserRange\tCloserLength\tCloserStrand\tCloserIdentity\n')
        for gapid in gapdict:
            if gapid in gapcloserdict:
                info = gapcloserdict[gapid]
                de.write(f'{".".join(gapid.split(".")[:-1])}\t{gapid.split(".")[-1]}\tClosed\t{info["sid"]}\t{info["range"]}\t{len(info["seq"]) if info["seq"] != '' else 'join'}\t{info["strand"]}\t{info["score"]}\n')
            else:
                de.write(f'{".".join(gapid.split(".")[:-1])}\t{gapid.split(".")[-1]}\tNot_closed\n')
    logger.info(f'[Output] Filling detail write to: {filldetailfile}')
    
    # make fasta
    filledfastafile = f'{prefix}.genome.filled.fasta'
    filledragpfile = f'{prefix}.genome.filled.modified.agp'
    draftgenomedict = util.readFastaAsDict(draftgenomefile)
    closedsidset = {'.'.join(gapid.split('.')[:-1]) for gapid in gapcloserdict}
    with open(filledfastafile, 'w') as w, open(filledragpfile, 'w') as ragp:
        chrfastadict = {}
        for sid, seq in draftgenomedict.items():
            if sid not in closedsidset:
                w.write(f'>{sid}\n{seq}\n')
                chrfastadict[sid] = seq
            else:
                matches = list(re.finditer(r'N{100,}', seq))
                segments = []
                start = 0
                for match in matches:
                    end = match.start()
                    segments.append((seq[start:end], start + 1, end))
                    start = match.end()
                segments.append((seq[start:], start + 1, len(seq)))
                
                seqlist = []
                if segments[0][0] != '':
                    seqlist.append((segments[0][0], 'P', sid, segments[0][1], segments[0][2], '+'))
                for i in range(len(matches)):
                    gapid = f'{sid}.{i+1}'
                    nextseq, nextstart, nextend = segments[i+1]
                    if gapid in gapcloserdict:
                        if gapcloserdict[gapid]['seq'] != '':
                            seqlist.append((gapcloserdict[gapid]['seq'], 'W', gapcloserdict[gapid]['sid'], 
                                            gapcloserdict[gapid]['range'].split('-')[0], gapcloserdict[gapid]['range'].split('-')[1], 
                                            gapcloserdict[gapid]['strand']))
                            if nextseq != '':
                                seqlist.append((nextseq, 'P', sid, nextstart, nextend, '+'))
                        else:
                            trimlen = gapcloserdict[gapid]['range']
                            trimmedseq = nextseq[trimlen:]
                            trimmedstart = nextstart + trimlen
                            if trimmedseq != '':
                                seqlist.append((trimmedseq, 'P', sid, trimmedstart, nextend, '+'))
                    else:
                        seqlist.append((gapdict[gapid], 'U' if len(gapdict[gapid]) == 100 else 'N', len(gapdict[gapid]), 'scaffold', 'yes', 'unspecified'))
                        if nextseq != '':
                            seqlist.append((nextseq, 'P', sid, nextstart, nextend, '+'))
                newseq = ''
                partnum = 1
                for subseq, agp5, agp6, agp7, agp8, agp9 in seqlist:
                    if subseq == '':
                        continue
                    ragp.write(f'{sid}\t{len(newseq)+1}\t{len(newseq)+len(subseq)}\t{partnum}\t{agp5}\t{agp6}\t{agp7}\t{agp8}\t{agp9}\n')
                    newseq += subseq
                    partnum += 1
                w.write(f'>{sid}\n{newseq}\n')
                chrfastadict[f'{sid}'] = newseq
    logger.info(f'[Output] Filled genome fasta file write to: {filledfastafile}')
    logger.info(f'[Output] Modified chromosome agp file write to: {filledragpfile}')
                
    # make stat
    filledstatfile = f'{prefix}.genome.filled.stat'
    with open(filledstatfile, 'w') as info:
        totallen = 0
        gc = 0
        for chrs in chrfastadict:
            totallen += len(chrfastadict[chrs])
            gc += chrfastadict[chrs].count('G') + chrfastadict[chrs].count('C')
        gccontent = gc / totallen
        info.write(f'# Total Size: {totallen}\n')
        info.write(f'# GC content: {gccontent}\n')
        info.write(f'# ChrID\tLength\tGapcount\tGaplocus\n')
        for sid, seq in chrfastadict.items():
            if 'N'*100 in seq:
                count = 0
                locus = []
                gapsitelist = [r.span() for r in re.finditer(r'N+', seq)]
                for gapsite in gapsitelist:
                    start = gapsite[0] + 1
                    end = gapsite[1]
                    count += 1
                    locus.append(f'{start}-{end}')
                locus = "\t".join(locus)
                info.write(f'{sid}\t{len(seq)}\t{count}\t{locus}\n')
            else:
                info.write(f'{sid}\t{len(seq)}\t0\n')
    logger.info(f'[Output] Filled genome stat write to: {filledstatfile}')
    
    # make plot
    if noplot != True:
        agpfile = f'tmp/{prefix}.genome.agp'
        util.agpGap(filledfastafile, agpfile)
        util.drawgenome(agpfile, f'{prefix}.genome.filled')

### RUN ###
def main(inarg=None):
    # Argparse
    parser = argparse.ArgumentParser(
        description='GapFiller: long-reads based gapfilling tool',
        prog='quartet GapFiller',
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    
    parser.add_argument('-d', dest='draft_genome',required=True, help='(*Required) Draft genome file to be filled, FASTA format.')
    parser.add_argument('-g', dest='gapcloser_contig', nargs='+', required=True, help='(*Required) All contigs files (accept multiple file) used to fill gaps, FASTA format.')
    parser.add_argument('-f', dest='flanking_len', type=int, default=5000, help='The flanking seq length of gap used to anchor (bp), default: 5000')
    parser.add_argument('-l', dest='min_alignment_length', type=int, default=1000, help='The min alignment length to be select (bp), default: 1000')
    parser.add_argument('-i', dest='min_alignment_identity', type=float, default=40, help='The min alignment identity to be select (%%), default: 40')
    parser.add_argument('-m', dest='max_filling_len', type=int, default=1000000, help='The max sequence length acceptable to fill any gaps, default: 1000000')
    parser.add_argument('-a', dest='aligner', choices=['minimap2', 'unimap'], default='minimap2', help='Specify alignment program (support minimap2 and unimap), default: minimap2')
    parser.add_argument('-p', dest='prefix', default='quarTeT', help='The prefix used on generated files, default: quarTeT')
    parser.add_argument('-t', dest='threads', default='1', help='Use number of threads, default: 1')
    parser.add_argument('--enablejoin', dest='enablejoin', action='store_true', default=False, help='Enable join mode to close the gaps. (Unstable)')
    parser.add_argument('--joinonly', dest='joinonly', action='store_true', default=False, help='Use only join mode without fill, should be used with --enablejoin.')
    parser.add_argument('--join-min-overlap', dest='join_min_overlap', type=int, default=50, help='The min overlap length required for join on draft genome components (bp), default: 50')
    parser.add_argument('--join-min-identity', dest='join_min_identity', type=float, default=30, help='The min overlap identity required for join on draft genome components (%%), default: 30')
    parser.add_argument('--overwrite', dest='overwrite', action='store_true', default=False, help='Overwrite existing alignment file instead of reuse.')
    parser.add_argument('--minimapoption', dest='minimapoption', default='-x asm5', help='Pass additional parameters to minimap2 program, default: -x asm5')
    parser.add_argument('--noplot', dest='noplot', action='store_true', default=False, help='Skip all ploting.')

    args = parser.parse_args() if inarg is None else parser.parse_args(inarg)

    # parse input parameters
    draftgenomefile = args.draft_genome
    gapclosercontigfilelist = [x for x in args.gapcloser_contig]
    flanking = int(args.flanking_len)
    minalignmentlength2 = int(args.min_alignment_length)
    if minalignmentlength2 > flanking:
        logger.error('min_alignment_length should be less than flanking_len.')
        sys.exit(1)
    minalignmentidentity2 = float(args.min_alignment_identity) / 100
    if minalignmentidentity2 < 0 or minalignmentidentity2 > 1:
        logger.error('min_alignment_identity should be within 0~100.')
        sys.exit(1)
    maxfillinglen = int(args.max_filling_len)
    prefix = args.prefix
    threads = args.threads
    minimapoption = args.minimapoption + f' -t {threads}'
    overwrite = args.overwrite
    aligner = args.aligner
    enablejoin = args.enablejoin
    joinonly = args.joinonly
    joinminoverlap = int(args.join_min_overlap)
    if joinminoverlap < 1:
        logger.error('join_min_overlap should be at least 1.')
        sys.exit(1)
    joinminidentity = float(args.join_min_identity) / 100
    if joinminidentity < 0 or joinminidentity > 1:
        logger.error('join_min_identity should be within 0~100.')
        sys.exit(1)
    noplot = args.noplot

    # check prerequisites
    util.check_prerequisite([aligner])

    # run
    logger.info(f'Parameters: draftgenomefile={draftgenomefile}, gapclosercontigfilelist={gapclosercontigfilelist}, '+
                f'flanking={flanking}, minalignmentlength2={minalignmentlength2}, minalignmentidentity2={minalignmentidentity2}, '+
                f'maxfillinglen={maxfillinglen}, aligner={aligner}, prefix={prefix}, threads={threads}, '+
                f'minimapoption={minimapoption}, overwrite={overwrite}, enablejoin={enablejoin}, '+
                f'joinonly={joinonly}, joinminoverlap={joinminoverlap}, joinminidentity={joinminidentity}, noplot={noplot}')
    GapFiller(draftgenomefile, gapclosercontigfilelist, flanking, minalignmentlength2, minalignmentidentity2, 
            maxfillinglen, prefix, threads, minimapoption, overwrite, enablejoin, joinonly, 
            joinminoverlap, joinminidentity, noplot, aligner)
    logger.info('Done.')
