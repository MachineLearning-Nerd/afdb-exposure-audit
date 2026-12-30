"""Offline independent audit. Use the moluq virtualenv interpreter.

python -I audit_e430.py             # writes the independent report
python -I audit_e430.py --compare   # adds comparisons to that report
"""
import json
import re
import sys
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

ROOT = Path('/home/dineshai/Drives/Code/AllCode/moluq')
OUT = Path(__file__).resolve().with_suffix('.json')
VER = ROOT / 'paper/arxiv/verification/out'
ABSENT = 'E422_ABSENT_FROM_SNAPSHOT'


def read(path):
    return json.loads((ROOT / path).read_bytes())


def digest(data):
    return sha256(data).hexdigest()


def raw(receipt):
    data = (ROOT / 'results/e422/raw' / receipt['raw_name']).read_bytes()
    assert digest(data) == receipt['sha256'] == receipt['raw_name']
    assert len(data) == receipt['bytes_len']
    return data


def triple(row):
    return row['entry'], row['chain'], row['accession']


def flow(keys):
    return dict(proteins=len({a for e,c,a in keys}), entries=len({e for e,c,a in keys}),
                pairs=len({(a,e) for e,c,a in keys}), segments=len(keys))


def errors(rows):
    n = len(rows)
    high = sum(x['plddt'] >= 90 for x in rows)
    low = sum(x['lddt'] < .60 for x in rows)
    both = sum(x['lddt'] < .60 and x['plddt'] >= 90 for x in rows)
    return dict(rows=n, confident=high, low_lddt=low, confident_errors=both,
                low_pct=100*low/n if n else None, error_pct=100*both/high if high else None)


def census():
    results, ledgers, failures, models, metadata = {}, {}, {}, defaultdict(list), defaultdict(list)
    mapped_segments = {}
    ref = {}
    for run, end in [(422,4), (427,12)]:
        first, segments, enumerated, mapped = {}, Counter(), set(), set()
        codes = defaultdict(Counter)
        by_batch, failed, pooled = {}, [], []
        for i in range(1,end+1):
            b = read(f'results/e{run}/batches/e422_batch{i:02}_checkpoint.json')
            rows = b['rows']
            assert len(rows) == b['n_rows'] and b['batch_index'] == i
            counts = Counter(map(triple, rows))
            for e,c,a in counts:
                first.setdefault(a,i)
            segments.update(counts)
            if i <= 4:
                pooled.extend(rows)
            for kind, items in b['exclusions'].items():
                codes[kind].update(x['code'] for x in items)
            for x in b['exclusions']['triple_failures']:
                failed.append(((i,*triple(x)),x["code"]))
            entries, responses, parsed = [], set(), set()
            for r in b['receipts']:
                role = r['role']
                key = r['url'].split('/')[-1]
                if 'CENSUS_SEARCH' in role:
                    page = json.loads(raw(r))
                    assert page['total_count'] == b['census_entries']
                    entries.extend(z['identifier'].lower() for z in page['result_set'])
                elif 'MAPPINGS' in role:
                    responses.add(key)
                    if r['status'] != 200:
                        continue
                    doc = json.loads(raw(r))
                    records = doc[key]['UniProt']
                    hits = [(key,m['chain_id'],a,m) for a,v in records.items()
                            for m in v['mappings']]
                    if hits:
                        parsed.add(key)
                    if run == 422:
                        for e,c,a,m in hits:
                            mapped_segments.setdefault((e,c,a),[]).append(m)
                elif run == 427 and 'METADATA' in role and r['status']==200:
                    metadata[key].append((i,r))
                elif run == 427 and 'CHILD' in role:
                    a = re.fullmatch(r'https://alphafold\.ebi\.ac\.uk/files/AF-(.+)-F1-model_v6\.cif',r['url'])[1]
                    models[a].append((i,r))
                elif run == 422 and 'ENTRY_FILES' in role:
                    ref[key.split('.')[0]] = r
            assert len(entries) == len(set(entries)) == b['census_entries']
            assert responses == set(entries) and not enumerated.intersection(entries)
            enumerated.update(entries)
            usable = responses - {x['entry'] for x in b['exclusions']['mapping_failures']}
            assert len(usable) == b['entries_with_mappings']
            assert {e for e,c,a in counts} <= usable
            mapped.update(usable)
            by_batch[i] = dict(**flow(counts), enumerated=len(entries), mapped=len(usable),
                               raw_mapping_difference=sorted(parsed ^ usable),
                               first_scored=sum(v == i for v in first.values()))
            if i <= 4:
                by_batch[i]['residue_counts'] = errors(rows)
            if i in (4,12):
                name = f'e{run}_1-{i}'
                ledgers[name] = segments.copy()
                failures[name] = failed.copy()
                results[name] = dict(**flow(segments), enumerated=len(enumerated), mapped=len(mapped),
                                     first_batch=first.copy(), by_batch=by_batch.copy(),
                                     exclusions={k:v.copy() for k,v in codes.items()},
                                     segment_rows=[[*t,n] for t,n in sorted(segments.items())])
                if i == 4:
                    results[name]['residues'] = errors(pooled)
    return results,ledgers,failures,models,metadata,mapped_segments,ref


def isoforms(ledgers,failures,metadata):
    records = read('results/e422/manifest_checkpoint.json')['records']
    variants = defaultdict(list)
    for record in records:
        a = record['accession']
        if re.search(r'-[0-9]+$',a):
            variants[a.split('-')[0]].append(a)
    full = failures['e427_1-12']
    absent = {a for (i,e,c,a),code in full if code == ABSENT}
    scored = {a for e,c,a in ledgers['e427_1-12']}
    excluded = absent - scored
    info = dict(manifest_variants=variants, scored_bases=sorted(variants.keys() & scored),
                scored_and_absent=sorted(absent & scored), excluded=sorted(excluded))
    for name,data in failures.items():
        chains = [(i,e,c,a) for (i,e,c,a),code in data
                  if code == ABSENT and a in excluded and a in variants]
        n = Counter(a for i,e,c,a in set(chains))
        shared = defaultdict(set)
        for i,e,c,a in chains:
            shared[e+" "+c].add(a)
        info[name] = dict(proteins=len(n), triples=len(set(chains)), failure_rows=len(chains), per_accession=n,
                          shared={k:sorted(v) for k,v in shared.items() if len(v)>1},
                          unique_entry_chain=len({(e,c) for i,e,c,a in chains}),
                          scored=sorted(set(n) & {a for e,c,a in ledgers[name]}))
    evidence = {}
    for a in sorted(variants.keys() & excluded):
        reports = []
        for i,r in metadata[a]:
            models = json.loads(raw(r))
            chosen = min(models,key=lambda x:(x['modelCreatedDate'],x['modelEntityId']))
            reports.append(dict(batch=i, first=models[0]['uniprotAccession'],
                                tie_for_earliest=sum(m["modelCreatedDate"]==chosen["modelCreatedDate"] for m in models)>1,
                                selected=chosen['uniprotAccession'],
                                canonical_present=any(m['uniprotAccession']==a for m in models)))
        evidence[a] = reports
    info['metadata'] = evidence
    info['first_response_record'] = Counter(
        'canonical' if r['first']==a else 'isoform' for a,rs in evidence.items() for r in rs[:1])
    info['selection'] = Counter(
        'earliest_date_tie' if r['tie_for_earliest'] else 'unique_earliest'
        for rs in evidence.values() for r in rs[:1])
    for field in ['first','selected','canonical_present']:
        info[field+'_exceptions'] = [a for a,rs in evidence.items()
            if not rs or not all(r[field] if field=='canonical_present' else r[field] in variants[a] for r in rs)]
    return info


# Read the requested categories from the hash-delimited blocks in these mmCIF files.
# Quoted strings, semicolon fields and wrapped loop rows are tokens, independent of line splits.
TOKEN = re.compile(r"""^;.*?^;(?=\s|$)|'(?:.*?)'(?=\s|$)|"(?:.*?)"(?=\s|$)|\S+""",re.M|re.S)


def category(text,name):
    prefix = '_'+name+'.'
    singles = {}
    for match in re.finditer(r'^'+re.escape(prefix),text,re.M):
        begin = match.start()
        if text[max(0,begin-6):begin] == 'loop_\n':
            stop = text.index('\n#',begin)
            tokens = (m[0].strip('"\'') for m in TOKEN.finditer(text,begin,stop))
            cols = []
            for value in tokens:
                if value.startswith(prefix):
                    cols.append(value[len(prefix):])
                else:
                    row = [value]
                    break
            else:
                return
            for value in tokens:
                if len(row)==len(cols):
                    yield dict(zip(cols,row,strict=True))
                    row = []
                row.append(value)
            yield dict(zip(cols,row,strict=True))
            return
        tag, val = (m[0] for m in list_tokens(text,begin,2))
        singles[tag[len(prefix):]] = val.strip('"\'')
    if singles:
        yield singles


def list_tokens(text,begin,count):
    tokens = TOKEN.finditer(text,begin)
    for _ in range(count):
        yield next(tokens)


def trigger(ledgers,failures,mappings,ref):
    old,new = ledgers['e422_1-4'],ledgers['e427_1-4']
    roster = {a for e,c,a in old}
    found = {k:v for k,v in mappings.items() if k[2] in roster}
    trigger_keys = Counter(k for k,v in found.items() for m in v if m['start']['author_residue_number'] is None)
    v7 = read(VER/'v7_trigger_prevalence.json')
    ac = Counter(k[2] for k,v in found.items() for m in v)
    check = Counter((x['entry'],x['chain_id'],x['accession']) for x in v7['triggered_segments'])
    extras = []
    for t in sorted(found.keys()-old.keys()):
        e,c,a = t
        m, = found[t]
        bounds = [m[x]['author_residue_number'] or m[x]['residue_number'] for x in ['start','end']]
        item = dict(key=t,original_bounds=bounds,empty_range=bounds[0]>bounds[1], corrected_rows=new[t],
                    exclusions={k:[code for (i,*key),code in f if tuple(key)==t]
                                for k,f in failures.items() if k.endswith('-4')},mapping=m)
        if not item['empty_range']:
            atoms = category(raw(ref[e]).decode(),'atom_site')
            item['ca_atoms'] = sum(x['auth_asym_id']==c and x['label_atom_id']=='CA' and
                x['pdbx_PDB_model_num']=='1' and x['label_alt_id'] in ['.','?','A'] for x in atoms)
        extras.append(item)
    return dict(segments=sum(ac.values()), unique_keys=len(found), original=len(old),corrected=len(new),
                missing_from_sifts=sorted(old.keys()-found.keys()), extra=extras,
                triggered=trigger_keys.total(),triggered_match_v7=check==trigger_keys,
                counts_match_v7=ac=={a:v['segments'] for a,v in v7['per_accession'].items()},
                v7_mapped=v7['core_label_free']['segments']['mapped'])


def base():
    results,ledgers,failures,models,metadata,mappings,ref = census()
    info = isoforms(ledgers,failures,metadata)
    return dict(census=results, isoforms=info, trigger=trigger(ledgers,failures,mappings,ref)),models


def save(report):
    OUT.write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')


if __name__=='__main__' and '--base' in sys.argv:
    save(base()[0])
    sys.exit()

def cache(kind,summary):
    directory = ROOT / 'data/e430' / kind / 'http'
    counts = Counter()
    for path in sorted(directory.glob('*.json')):
        d = read(path)
        assert digest(d['body'].encode()) == d['sha256'], path
        counts[f"{d['method']} {d['status']}"] += 1
        yield d
    summary[kind] = dict(verified=counts.total(), http=counts)


def search_key(request):
    q = json.loads(request)
    assert q['return_type']=='entry' and q['request_options']==dict(results_verbosity='compact',return_all_hits=True)
    group = q['query']
    assert group['type']=='group' and group['logical_operator']=='and'
    nodes = group['nodes'].copy()
    nodes.remove(dict(type='terminal',service='text',parameters=dict(
        attribute='rcsb_accession_info.initial_release_date',operator='less_or_equal',value='2018-04-30T23:59:59Z')))
    node, = nodes
    assert node['type']=='terminal'
    p = node['parameters']
    value = p.pop('value')
    if node['service']=='sequence':
        label = {.95:'SEQ95',.30:'SEQ30'}[p.pop('identity_cutoff')]
        assert p == dict(sequence_type='protein',evalue_cutoff=.1)
    else:
        label = 'SAME_ACCESSION'
        assert node['service']=='text' and p == dict(operator='exact_match', attribute=
            'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession')
    return label,value


def homology(universe,summary):
    sequences, searches, problems, examples = {},{},{},{}
    for d in cache('homology',summary):
        status,body = d['status'],d['body']
        if d['method']=='GET':
            a = re.fullmatch(r'https://rest\.uniprot\.org/uniprotkb/([A-Z0-9]+)\.fasta',d['url'])[1]
            assert a not in sequences and d['request_body'] is None
            lines = body.splitlines()
            seq = ''.join(lines[1:])
            if status!=200 or not re.fullmatch('[A-Z]+',seq) or not re.match(r'^>(sp|tr)\|'+a+r'\|',lines[0]):
                problems[a] = f'UniProt HTTP {status}, {len(body)} characters, no verified sequence'
                seq = None
            sequences[a] = seq
        else:
            assert d['method']=='POST' and d['url']=='https://search.rcsb.org/rcsbsearch/v2/query'
            key = search_key(d['request_body'])
            assert key not in searches
            n = None
            if status==204:
                assert not body
                n = 0
            if status==200:
                response = json.loads(body)
                assert response['result_type']=='entry'
                n = response['total_count']
                assert n == len(response['result_set'])
            searches[key] = n
            if n is not None:
                examples[key] = sorted(response["result_set"])[:20] if n else []
    proteins, used = {},set()
    groups = defaultdict(list)
    for a in sorted(universe):
        seq = sequences.get(a)
        if seq:
            groups[seq].append(a)
        keys = [('SAME_ACCESSION',a),('SEQ95',seq),('SEQ30',seq)]
        hits = {label:searches.get((label,value)) for label,value in keys}
        used.update(keys)
        if None in hits.values():
            label = 'QUERY_FAILED'
            problems.setdefault(a,'missing or failed search')
        else:
            label = next((k for k,v in hits.items() if v), 'NOVEL')
        proteins[a] = dict(homology=label, hits=hits, hit_ids={k:examples[k,v] for k,v in keys if (k,v) in examples}, seq_len=len(seq) if seq else None,
                           sequence_sha256=digest(seq.encode()) if seq else None)
    assert not (searches.keys()-used) and not (sequences.keys()-universe)
    summary['homology'].update(fasta=len(sequences), unique_sequences=len(groups),
        shared_sequences=[v for v in groups.values() if len(v)>1], failures=problems,
        searches=Counter(k for k,v in searches))
    return proteins


def parse_model(receipts,a):
    assert len({r['raw_name'] for i,r in receipts})==1
    for i,r in receipts:
        assert r['status']==200
        data = raw(r)
    text = data.decode()
    def rows(name):
        return list(category(text,name))
    group, = rows('ma_model_list')
    chains = {r['template_id']:r['template_auth_asym_id'] for r in rows('ma_template_details')}
    templates = []
    refs = rows('ma_template_ref_db_details')
    assert len(chains)==len(refs) and set(chains)=={r['template_id'] for r in refs}
    assert ('_ma_template_ref_db_details.' in text)==bool(refs)
    for row in refs:
        assert row['db_name']=='PDB'
        templates.append([row['db_accession_code'].upper(),chains[row['template_id']]])
    target, = rows("ma_target_ref_db_details")
    return dict(target=target["db_accession"],sha256=digest(data), batches=[i for i,r in receipts], templates=templates,
                group=group['model_group_name'], software=[r['name']+' '+r['version'] for r in rows('software')])


def lookup(ids,summary):
    tables = {'sifts':{},'rcsb':{}}
    for d in cache('templates',summary):
        assert d['method']=='GET' and d['request_body'] is None
        url = d['url']
        code = url.split('/')[-1].upper()
        assert code in ids
        if d['status'] not in [200,204]:
            continue
        body = json.loads(d['body']) if d['status']==200 else {}
        rec = dict(status=d['status'],ok=True)
        if url=='https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/'+code.lower():
            channel = 'sifts'
            block = body[code.lower()]['UniProt'] if body else {}
            chains = {a:sorted({m['chain_id'] for m in x['mappings']}) for a,x in block.items()}
            rec.update(chains=chains,uniprot=sorted(block))
        else:
            assert url=='https://data.rcsb.org/rest/v1/core/entry/'+code
            channel = 'rcsb'
            assert body['rcsb_id']==code
            dates = body['rcsb_accession_info']
            rec.update({k:dates[k][:10] for k in ('deposit_date','initial_release_date')})
        assert code not in tables[channel]
        tables[channel][code] = rec
    for channel,table in tables.items():
        summary[channel+'_missing'] = sorted(ids-table.keys())
    return tables


def check_lookup(tables,ids):
    claimed = read('results/e430/template_lookups.json')
    diffs = {}
    missing_status = defaultdict(Counter)
    for code in sorted(ids|claimed.keys()):
        for channel,table in tables.items():
            ref = claimed.get(code,{}).get(channel,{})
            if code in ids and code not in table and ref.get('ok') is False and ref['status'] not in (200,204):
                missing_status[channel][str(ref['status'])] += 1
            elif table.get(code)!=ref:
                diffs[channel+' '+code]=[table.get(code),ref]
    return dict(compared=len(ids), discrepancies=diffs, uncached_reported_status=missing_status)


def classify_templates(proteins,models,roster,summary):
    ids = set()
    for a in sorted(roster):
        m = parse_model(models[a],a)
        proteins[a].update(m)
        ids.update(p for p,c in m['templates'])
    tables = lookup(ids,summary)
    mapping,dates = tables['sifts'],tables['rcsb']
    summary['lookup_comparison'] = check_lookup(tables,ids)
    releases = {p:v['initial_release_date'] for p,v in dates.items()}
    summary.update(model_files=len(roster), model_receipts=sum(len(models[a]) for a in roster),
        unique_templates=len(ids), earliest=min(releases.values()), latest=max(releases.values()),
        post_limit=sorted(p for p,v in releases.items() if v>'2021-02-15'),
        groups=Counter(proteins[a]['group'] for a in roster),
        software=Counter(s for a in roster for s in proteins[a]['software']),
        template_counts=Counter(len(proteins[a]['templates']) for a in roster))
    for a in roster:
        m = proteins[a]
        refs = m['templates']
        unresolved = sorted({p for p,c in refs if p not in mapping})
        matched = [(p,c,u,c in chains) for p,c in refs if p in mapping
                   for u,chains in mapping[p]['chains'].items() if re.sub(r'-\d+$','',u)==a and chains]
        fallback = 'NONE' if not refs else ('UNRESOLVED' if unresolved else 'OTHER')
        m.update(releases=[releases.get(p) for p,c in refs],template='SAME_ACC' if matched else fallback,
                 chain='SAME_ACC' if any(t[3] for t in matched) else fallback,
                 matches=matched, unresolved=unresolved,
                 latest=max((releases[p] for p,c in refs if p in releases),default=None))
    summary['chain_differences'] = sorted(a for a in roster if proteins[a]['chain']!=proteins[a]['template'])
    summary['isoform_only'] = sorted(a for a in roster if proteins[a]['matches'] and
                                  all(t[2]!=a for t in proteins[a]['matches']))


def summarize(data,keys):
    keys = sorted(keys)
    result = dict(n=len(keys),homology=Counter(data[a]['homology'] for a in keys))
    h = result['homology']
    result['close'] = h['SAME_ACCESSION']+h['SEQ95']
    result['any'] = result['close']+h['SEQ30']
    if keys and 'template' in data[keys[0]]:
        cross = defaultdict(Counter)
        for a in keys:
            cross[data[a]['homology']][data[a]['template']] += 1
        result.update(template=Counter(data[a]['template'] for a in keys),
                      chain=Counter(data[a]['chain'] for a in keys), cross=cross,
                      novel_same=[a for a in keys if data[a]['homology']=='NOVEL' and data[a]['template']=='SAME_ACC'])
    return result


def recompute():
    report,models = base()
    checks = report['checks'] = {}
    census_info = report['census']
    original = census_info['e422_1-4']['first_batch']
    first = census_info['e427_1-12']['first_batch']
    excluded = set(report['isoforms']['excluded'])
    data = homology(first.keys()|excluded,checks)
    for a,b in first.items():
        data[a]['first_batch'] = b
    classify_templates(data,models,first,checks)
    groups = {'original':original,'scored':first,'excluded':excluded}
    for lo in [1,5,9]:
        groups[f'{lo}-{lo+3}'] = [a for a,b in first.items() if lo<=b<=lo+3]
    report['groups'] = {k:summarize(data,keys) for k,keys in groups.items()}
    report['proteins'] = data
    old = read(VER/'v2_prior_exposure.json')['accessions']
    prior = {a:v['training']['class'] for a,v in old.items() if v['in_e422']}
    new = read(VER/'v2c_extension.json')['results']['a_e427_e422_ledger_new']['accessions']
    v5 = read(VER/'v5_templates.json')['results']['per_accession']
    assert prior.keys()==original.keys()==v5.keys()
    prior.update({a:v['training']['class'] for a,v in new.items()})
    assert prior.keys()==census_info['e427_1-4']['first_batch'].keys()
    for key,ref in [('homology',prior),('template',{a:v['template_class'] for a,v in v5.items()})]:
        checks[key+'_agreement'] = dict(n=len(ref),prior_counts=Counter(ref.values()),
                differences={a:[v,data[a][key]] for a,v in ref.items() if v!=data[a][key]})
    save(report)


if __name__=='__main__' and len(sys.argv)==1:
    recompute()

def compare():
    # Only open the experiment outputs after the independent report was saved.
    report = json.loads(OUT.read_bytes())
    data,groups,checks = report['proteins'], report['groups'], report['checks']
    scored = groups['scored']
    full = report['census']['e427_1-12']
    stats = read('results/e430/stats.json')
    main = read('results/e430/proteins.json')
    excluded = read('results/e430/excluded.json')
    receipts = read('results/e430/receipts.json')
    comp = report['comparison'] = {}
    def select(label,fields):
        return {k:groups[label][k] for k in fields.split()}
    def agreement(key):
        v = checks[key+'_agreement']
        return dict(n=v['n'],differ=v['differences'])
    no_acc = sorted(a for a,v in data.items() if v.get('template')=='SAME_ACC' and v['hits']['SAME_ACCESSION']==0)
    expected = dict(**select('scored','n close homology template'),
        template_chain_level=scored['chain'],
        flow=dict(proteins=full['proteins'],accession_entry_pairs=full['pairs'],chain_segments=full['segments'],
                  census_entries=full['enumerated'],entries_with_mapping=full['mapped'],scored_entries=full['entries']),
        blocks={k:select(k,'n close homology template') for k in ('1-4','5-8','9-12')},
        excluded=select('excluded','n close homology'),
        exclusion_codes={kind+':'+code:n for kind,v in full['exclusions'].items() for code,n in v.items()},
        crosstab_homology_x_template={h+'|'+t:n for h,row in scored['cross'].items() for t,n in row.items()},
        template_release_range=[checks['earliest'],checks['latest']],model_groups=checks['groups'],
        templates_per_model=checks['template_counts'], novel_with_same_protein_template=scored['novel_same'],
        no_same_accession_but_same_protein_template=no_acc,
        target_mismatch=sorted(a for a in full['first_batch'] if data[a]['target']!=a),
        template_errors={},registration='docs/e430_registration.md',
        agreement_v2=agreement('homology'),agreement_v5=dict(**agreement('template'),
            not_in_roster=sorted(report['census']['e422_1-4']['first_batch'].keys()-full['first_batch'].keys())))
    def diff(left,right):
        return {k:dict(claim=left.get(k),recomputed=right.get(k)) for k in left.keys()|right.keys()
                if k not in left or k not in right or left[k]!=right[k]}
    def numeric(obj):
        if isinstance(obj,dict):
            return sum(map(numeric,obj.values()))
        if isinstance(obj,list):
            return sum(map(numeric,obj))
        return int(isinstance(obj,(int,float)))
    comp['stats_numeric_count'] = numeric(stats)
    comp['stats_differences'] = diff({k:v for k,v in stats.items() if k!='utc'},expected)
    comp['stats_ignoring_timestamp_numeric_mismatches'] = [k for k in comp['stats_differences']
        if numeric(stats.get(k)) or numeric(expected.get(k))]
    comp['class_differences'] = {}
    comp['class_comparisons'] = Counter()
    for name,published in [('proteins',main),('excluded',excluded)]:
        computed = {}
        for a,v in data.items():
            if ('first_batch' in v)!=(name=='proteins'):
                continue
            h = {'class':v['homology'],'seq_len':v['seq_len'],'date':'2018-04-30'}
            h.update({k.lower():n for k,n in v['hits'].items()})
            h.update({k.lower()+'_ids':ids for k,ids in v['hit_ids'].items()})
            computed[a] = h
            if name=='proteins':
                t = {'class':v['template'],'class_chain':v['chain'],'n_model_files':1,
                     'raw_name':v['sha256'],'target':v['target'],'model_group':[v['group']],
                     'templates':[dict(pdb_id=p,chain=c,release=date)
                                  for (p,c),date in zip(v['templates'],v['releases'],strict=True)]}
                computed[a] = dict(first_batch=v['first_batch'],homology=h,template=t)
            pub = published.get(a,{})
            pairs = dict(homology=(pub.get('homology',pub).get('class'),v['homology']))
            if name=='proteins':
                for key,field in [('template','class'),('chain','class_chain')]:
                    pairs[key] = (pub.get('template',{}).get(field),v[key])
            for k,(x,y) in pairs.items():
                comp['class_comparisons'][name+'.'+k]+=1
                if x!=y:
                    comp['class_differences'][a+'.'+k] = [x,y]
        comp[name+'_differences'] = diff(published,computed)
        comp[name+'_numeric_count'] = numeric(published)
    comp['checkpoint_hash_mismatches'] = [k for k,v in receipts['inputs_sha256'].items()
                                         if digest((ROOT/k).read_bytes())!=v]
    for kind in ('homology','templates'):
        items = receipts[kind]
        def key(r):
            return r['url'],r['status'],r['sha256']
        cached = {key(r) for r in cache(kind,{})}
        comp[kind+'_receipts'] = dict(count=len(items),unreceipted_cache_files=len(cached-set(map(key,items))),
            success_receipts_without_cached_body=[r for r in items if r['status'] in (200,204) and key(r) not in cached],
            failed=Counter(str(r['status']) for r in items if r['status'] not in (200,204)))
    comp['same_accession_positive'] = sum(data[a]['hits']['SAME_ACCESSION']>0 for a in full['first_batch'])
    comp['positive_close_evidence'] = sum(bool(data[a]['hits']['SAME_ACCESSION'] or data[a]['hits']['SEQ95'])
                                         for a in full['first_batch'])
    comp['failed_with_exact_hits'] = {a:v['hits']['SAME_ACCESSION'] for a,v in data.items()
        if v['homology']=='QUERY_FAILED' and v['hits']['SAME_ACCESSION']}
    comp['v5_newly_unresolved'] = {a:data[a]['unresolved'] for a in checks['template_agreement']['differences']}
    comp['code_hash_mismatches'] = []
    for name,path in [('v2',VER.parent/'v2_prior_exposure.py'),('v5',VER.parent/'v5_templates.py'),
                      ('e430',ROOT/'experiments/e430_census_exposure.py')]:
        if digest(path.read_bytes())!=receipts['code_sha256'][name]:
            comp['code_hash_mismatches'].append(name)
    save(report)


if __name__=='__main__' and sys.argv[1:]==['--compare']:
    compare()
