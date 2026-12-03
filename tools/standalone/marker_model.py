"""Assemble structured marker observations using draws from native gsim."""

import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import yaml


def read_csv(path):
    with path.open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    if not rows:
        raise ValueError(f'No rows for {path.name}')
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def native_simulation(launcher, document, recipe, target, exe):
    recipe.write_text(yaml.safe_dump(document, sort_keys=False), encoding='utf-8')
    command = [sys.executable, str(launcher), 'simulate', str(recipe), '--output', str(target)]
    if exe is not None:
        command.extend(['--exe', str(exe.resolve(strict=True))])
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode:
        raise ValueError(result.stderr.strip() or 'Native simulation failed')
    return json.loads((target/'simulation.json').read_text(encoding='utf-8'))


def breeding_values(directory):
    return {(r['animal'], r['trait']): float(r['true_breeding_value'])
            for r in read_csv(directory/'true_breeding_values.csv')}


def draw_effect(launcher, work, name, levels, traits, covariance, seed, exe):
    levels = sorted(set(levels))
    if not levels:
        raise ValueError(f'No levels for {name}')
    q = len(traits)
    identity = [[float(i==j) for j in range(q)] for i in range(q)]
    document = dict(schema='gsim.marker_free/v1', relationship='identity',
                    animals=len(levels), traits=traits, seed=seed, records_per_individual=1,
                    covariances={'genetic': covariance, 'residual': identity})
    target = work/name
    receipt = native_simulation(launcher, document, target.with_suffix('.yml'), target, exe)
    ids = [row['animal'] for row in read_csv(target/'pedigree.csv')]
    if len(ids) != len(levels):
        raise ValueError(f'Unexpected identity draw size for {name}')
    values = breeding_values(target)
    return {level: [values[animal, trait] for trait in traits]
            for level, animal in zip(levels, ids)}, receipt


def inherited_fractions(pedigree, groups, assignments_name, path, stride=1):
    if len(set(groups)) != len(groups) or len(groups) < 2:
        raise ValueError('Inherited group labels must be distinct')
    fractions = {}
    assignments = []
    q = len(groups)
    for i, row in enumerate(pedigree):
        proportion = [0.0]*q
        assigned = []
        for side, parent in enumerate((row['sire'], row['dam'])):
            if parent == '0':
                group = (i//stride + side) % q
                assigned.append(groups[group])
                proportion[group] += .5
            else:
                assigned.append('')
                for j, value in enumerate(fractions[parent]):
                    proportion[j] += .5*value
        fractions[row['animal']] = proportion
        assignments.append(dict(animal=row['animal'], sire_group=assigned[0], dam_group=assigned[1]))
    write_csv(path/assignments_name, assignments)
    return fractions


def assemble_population(data, pedigree, traits, settings, draw):
    if not settings:
        return
    phenotypes = read_csv(data/'phenotypes.csv')
    records = read_csv(data/'record_truth.csv')
    owners = {r['record_id']: r['animal'] for r in records}
    relatives = {r['animal']: r for r in pedigree}
    p = len(traits)
    inherited = {animal: [0.0]*p for animal in relatives}
    site_cov = settings.get('site_covariance')
    family_cov = settings.get('family_covariance')
    groups = settings.get('genetic_groups')
    bases = settings.get('metafounders')
    if groups:
        labels = groups['labels']
        fractions = inherited_fractions(pedigree, labels, 'group_assignments.csv', data)
        effects = {label: row for label, row in zip(labels, groups['means'])} if 'means' in groups else draw(
            'groups', labels, traits, groups['covariance'])
        for animal, row in fractions.items():
            for j in range(p):
                inherited[animal][j] += sum(w*effects[label][j] for w, label in zip(row, labels))
    if bases:
        labels = bases['labels']
        gamma = bases['gamma']
        covariance = bases['covariance']
        fractions = inherited_fractions(pedigree, labels, 'metafounder_assignments.csv', data, stride=11)
        joint = [[gamma[a][b]*covariance[i][j] for b in range(len(labels)) for j in range(p)]
                 for a in range(len(labels)) for i in range(p)]
        channels = [f'{label}_{trait}' for label in labels for trait in traits]
        effects = draw('metafounders', ['base'], channels, joint)['base']
        for animal, row in fractions.items():
            for j in range(p):
                inherited[animal][j] += sum(w*effects[a*p+j] for a, w in enumerate(row))
        write_csv(data/'metafounder_gamma.csv', [{'group': label, **dict(zip(labels, row))}
                                              for label, row in zip(labels, gamma)])
    if site_cov:
        sites = {record: f'S{1+(i*37+i//96)%96:03}' for i, record in enumerate(owners)}
        site = draw('site', sites.values(), traits, site_cov)
    if family_cov:
        families = {record: relatives[animal]['sire'] if relatives[animal]['sire']!='0' else animal
                    for record, animal in owners.items()}
        family = draw('family', families.values(), traits, family_cov)
    offsets = {}
    for record in owners:
        values = [0.0]*p
        for j in range(p):
            values[j] += site[sites[record]][j] if site_cov else 0.0
            values[j] += family[families[record]][j] if family_cov else 0.0
        offsets[record] = values
    for row in phenotypes:
        record = row['record_id']
        if site_cov:
            row['site'] = sites[record]
        if family_cov:
            row['family'] = families[record]
        for j in range(p):
            if row[traits[j]] != 'NA':
                row[traits[j]] = float(row[traits[j]]) + inherited[row['animal']][j] + offsets[record][j]
    columns = {t: j for j,t in enumerate(traits)}
    truth = read_csv(data/'true_breeding_values.csv')
    for row in truth:
        row['true_breeding_value'] = float(row['true_breeding_value']) + inherited[row['animal']][columns[row['trait']]]
    for row in records:
        j = columns[row['trait']]
        value = inherited[row['animal']][j]
        extra = offsets[row['record_id']][j]
        row['genetic'] = float(row['genetic']) + value
        row['site_family_effect'] = extra
        row['phenotype'] = float(row['phenotype']) + value + extra
    write_csv(data/'phenotypes.csv', phenotypes)
    write_csv(data/'record_truth.csv', records)
    write_csv(data/'true_breeding_values.csv', truth)


def project_channels(data, pedigree, traits, settings, draw):
    if len(traits) != 2 or settings['type'] not in ('maternal', 'random_slope'):
        raise ValueError('Channel projection requires two native marker channels')
    trait = settings['trait']
    direct, additional = traits
    base = breeding_values(data)
    native = read_csv(data/'record_truth.csv')
    relatives = {r['animal']: r for r in pedigree}
    projected = []
    phenotype = []
    genetic_values = []
    components = [{'animal': animal, direct: base[animal,direct], additional: base[animal,additional]}
                  for animal in relatives]
    visits = {}
    maternal = settings['type']=='maternal'
    if maternal:
        dams = {r['dam'] for r in pedigree}-{ '0' }
        environment = draw('maternal_environment', dams, [trait], [[settings['environment_variance']]])
        cohorts = {animal: f'C{i%8}' for i, animal in enumerate(relatives)}
    for row in native:
        if row['trait'] != direct:
            continue
        animal = row['animal']
        record = row['record_id']
        if maternal:
            dam = relatives[animal]['dam']
            if dam == '0':
                continue
            columns = {'mother_id': dam, 'cohort': cohorts[animal]}
            genetic = base[dam,additional]
            environment_value = environment[dam][0]
        else:
            visit = visits.get(animal, 0)
            age = settings['ages'][visit]
            visits[animal] = visit+1
            columns = {'age': age}
            genetic = age * base[animal,additional]
            environment_value = 0.0
        value = float(row['phenotype']) + genetic + environment_value
        row.update(trait=trait, genetic=float(row['genetic'])+genetic,
                   phenotype=value, projected_genetic=genetic, maternal_environment=environment_value)
        projected.append(row)
        if row['observed']=='1':
            phenotype.append({'record_id':record, 'animal':animal, **columns, trait:value})
        genetic_values.append(dict(record_id=record, animal=animal, trait=trait,
                                   true_breeding_value=base[animal,direct]+genetic))
    write_csv(data/'phenotypes.csv', phenotype)
    write_csv(data/'record_truth.csv', projected)
    write_csv(data/'record_genetic_truth.csv', genetic_values)
    write_csv(data/'genetic_channels.csv', components)
    write_csv(data/'true_breeding_values.csv', [dict(animal=a,trait=trait,true_breeding_value=base[a,direct])
                                               for a in relatives])
    if not maternal:
        write_csv(data/'grid.csv', [{'record_id':r['record_id'], 'animal':r['animal'], 'age':r['age']} for r in phenotype])


def project_random_regression(data, pedigree, channels, settings):
    """Project marker coefficients with trait-specific intercept residuals."""
    import math

    terms = settings.get('traits')
    ages = settings.get('ages')
    reserved = {'record_id', 'animal', 'age', 'occasion', 'trait', 'value'}
    if (not isinstance(terms, dict) or not terms or
            any(not isinstance(trait, str) or not trait or trait in reserved for trait in terms) or
            any(not isinstance(pair, list) or len(pair) != 2 or
                any(not isinstance(channel, str) for channel in pair) for pair in terms.values())):
        raise ValueError('Random regression needs a named intercept and slope pair for each output trait')
    if len(channels) != 2 * len(terms) or sorted(c for pair in terms.values() for c in pair) != sorted(channels):
        raise ValueError('Random regression must assign every native marker channel exactly once')
    if (not isinstance(ages, list) or not ages or any(type(age) not in (int, float) or
            not math.isfinite(age) for age in ages) or len(set(ages)) != len(ages)):
        raise ValueError('Random regression ages must be distinct finite visit values')

    coefficients = breeding_values(data)
    records = {}
    native_channels = set(channels)
    for row in read_csv(data/'record_truth.csv'):
        occasion = records.setdefault(row['record_id'], {})
        channel = row['trait']
        if channel not in native_channels or channel in occasion:
            raise ValueError('Unexpected or duplicate random regression channel')
        occasion[channel] = row
    visits = {}
    phenotypes, truth, record_genetic = [], [], []
    for record_id, occasion in records.items():
        if occasion.keys() != native_channels:
            raise ValueError('Incomplete random regression occasion')
        animal = occasion[channels[0]]['animal']
        visit = visits.get(animal, 0)
        if visit >= len(ages) or any(row['animal'] != animal for row in occasion.values()):
            raise ValueError('Random regression occasion does not match the age design')
        visits[animal] = visit + 1
        age = ages[visit]
        design = dict(record_id=record_id, animal=animal, age=age)
        values = {}
        for trait, (intercept, slope) in terms.items():
            row = occasion[intercept]
            addition = age * coefficients[animal, slope]
            curve = coefficients[animal, intercept] + addition
            value = float(row['phenotype']) + addition
            values[trait] = value if row['observed'] == '1' else 'NA'
            truth.append(dict(row, age=age, trait=trait, genetic=float(row['genetic'])+addition,
                              phenotype=value, projected_genetic=addition))
            record_genetic.append(dict(**design, trait=trait, true_breeding_value=curve))
        if any(value != 'NA' for value in values.values()):
            phenotypes.append(dict(design, **values))
    if any(count != len(ages) for count in visits.values()):
        raise ValueError('Random regression ages and visit counts differ')
    write_csv(data/'phenotypes.csv', phenotypes)
    write_csv(data/'record_truth.csv', truth)
    write_csv(data/'record_genetic_truth.csv', record_genetic)
    write_csv(data/'genetic_channels.csv', [
        {'animal': row['animal'], **{channel: coefficients[row['animal'], channel] for channel in channels}}
        for row in pedigree
    ])
    write_csv(data/'true_breeding_values.csv', [
        dict(animal=row['animal'], trait=trait, true_breeding_value=coefficients[row['animal'], intercept])
        for row in pedigree for trait, (intercept, _) in terms.items()
    ])
    grid = [{'record_id': f'{row["animal"]}-grid-{i}', 'animal': row['animal'], 'age': age}
            for row in pedigree for i, age in enumerate(ages)]
    write_csv(data/'grid.csv', grid)
    write_csv(data/'true_genetic_curves.csv', [
        dict(row, trait=trait, true_breeding_value=coefficients[row['animal'], intercept] +
             row['age'] * coefficients[row['animal'], slope])
        for row in grid for trait, (intercept, slope) in terms.items()
    ])
    return list(terms)


def write_long(data, traits):
    observed = []
    for row in read_csv(data/'phenotypes.csv'):
        design = {key:value for key,value in row.items() if key not in traits}
        for trait in traits:
            if row[trait]!='NA':
                observed.append({**design, 'record_id':f'{row["record_id"]}/{trait}',
                                 'occasion':row['record_id'], 'trait':trait, 'value':row[trait]})
    write_csv(data/'phenotypes-long.csv', observed)


def color_marker_effects(path, covariance, output):
    import numpy as np

    rows = [line.split() for line in Path(path).read_text(encoding='utf-8').splitlines()]
    weights = np.array([row[1:] for row in rows], dtype=float)
    weights -= weights.mean(axis=0)
    original = np.cov(weights, rowvar=False)
    covariance = np.asarray(covariance, dtype=float)
    # Keep the overall marker-effect scale of the supplied panel.
    covariance *= np.trace(original)/np.trace(covariance)
    independent = np.linalg.solve(np.linalg.cholesky(original), weights.T).T
    colored = independent @ np.linalg.cholesky(covariance).T
    with output.open('w', encoding='utf-8', newline='\n') as stream:
        for row, effect in zip(rows, colored):
            print(row[0], *(format(v,'.17g') for v in effect), file=stream)


def simulate(launcher, recipe, settings, output, exe):
    recipe = recipe.resolve(strict=True)
    output = output.resolve() if output is not None else (recipe.parent/settings['output']).resolve()
    if output.exists():
        raise ValueError('Preserve existing marker model dataset')
    unexpected = settings.keys() - {'schema','output','marker','effects','projection','long_observations',
                                   'marker_effect_covariance'}
    if unexpected:
        raise ValueError(f'Unknown marker model fields: {sorted(unexpected)}')
    marker = dict(settings['marker'], schema='gsim.simulation/v1')
    marker.pop('output', None)
    marker['inputs'] = {key: (recipe.parent/path).resolve(strict=True).as_posix()
                        for key,path in marker['inputs'].items()}
    traits = marker['traits']
    receipts = {}
    with TemporaryDirectory(prefix='.gsim-marker-', dir=output.parent) as temp:
        work = Path(temp)
        data = work/'data'
        if settings.get('marker_effect_covariance'):
            architecture = work/'effects.txt'
            color_marker_effects(marker['inputs']['effects'],settings['marker_effect_covariance'],architecture)
            marker['inputs']['effects'] = architecture.as_posix()
        original = native_simulation(launcher, marker, work/'marker.yml', data, exe)
        if settings.get('marker_effect_covariance'):
            architecture.rename(data/'marker_effects.txt')

        def draw(name, levels, channels, covariance):
            values, receipt = draw_effect(launcher, work, name, levels, channels, covariance,
                                          marker['seed']+1+len(receipts), exe)
            receipts[name] = receipt
            return values

        pedigree = read_csv(data/'pedigree.csv')
        assemble_population(data, pedigree, traits, settings.get('effects'), draw)
        projection = settings.get('projection')
        output_traits = traits
        if projection:
            if projection['type'] == 'random_regression':
                output_traits = project_random_regression(data, pedigree, traits, projection)
            else:
                project_channels(data, pedigree, traits, projection, draw)
                output_traits = [projection['trait']]
        if settings.get('long_observations'):
            write_long(data, output_traits)
        report = dict(accepted=True, format='gsim.marker_model/v1', animals=len(pedigree),
                      native_marker=original, native_effects=receipts,
                      recipe_sha256=hashlib.sha256(recipe.read_bytes()).hexdigest(),
                      files_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                    for p in sorted(data.iterdir()) if p.is_file() and p.name!='simulation.json'})
        (data/'simulation.json').write_text(json.dumps(report,indent=2)+'\n', encoding='utf-8')
        data.rename(output)
