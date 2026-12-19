"""Offline conversion of Treebeard's sampled test rows and XGBoost models.

Set PIXIE_TREE_DATA to a directory containing these inputs, then run this
script and decision_tree_benchmarks with the same environment. To fetch the
inputs from inside that directory:
curl -fsSL --remote-name-all 'https://raw.githubusercontent.com/asprasad/treebeard/12d2519bfe2b608664b5c2141bb02b6e5594abb9/xgb_models/{airline,higgs}_xgb_model_save.json{,.test.sampled.csv}'
"""

import csv
import json
import math
import os
import struct
from pathlib import Path


def f32(value):
    # Widen the same XGBoost values for the double benchmark.
    return struct.unpack('f', struct.pack('f', float(value)))[0]


def write_tree(out, tree, rows):
    left, right = tree['left_children'], tree['right_children']
    feature, default = tree['split_indices'], tree['default_left']
    threshold = list(map(f32, tree['split_conditions']))
    if any(tree['split_type']):
        raise ValueError('categorical split')
    nodes = [i for i, child in enumerate(left) if child != -1]
    leaves = [i for i, child in enumerate(left) if child == -1]
    ids = {i: j for j, i in enumerate(nodes)}
    ids.update({i: ~j for j, i in enumerate(leaves)})
    print(len(nodes), file=out)
    for i in nodes:
        print(feature[i], threshold[i], ids[left[i]], ids[right[i]],
              int(not default[i]), file=out)

    # Traverse in XGBoost node space, then rank leaves by original node ID.
    def original_leaf(row):
        i = 0
        while left[i] != -1:
            x = row[feature[i]]
            go_left = default[i] if math.isnan(x) else x < threshold[i]
            i = left[i] if go_left else right[i]
        return ~ids[i]

    print(*map(original_leaf, rows), file=out)


def prepare(name):
    base = Path(os.environ['PIXIE_TREE_DATA']) / name
    model = base.with_name(name + '_xgb_model_save.json')
    learner = json.loads(model.read_text())['learner']
    trees = learner['gradient_booster']['model']['trees']
    width = int(learner['learner_model_param']['num_feature'])
    with open(f'{model}.test.sampled.csv') as src:
        rows = [list(map(f32, row[:-1])) for row in csv.reader(src)]
    if not rows or any(len(row) != width for row in rows):
        raise ValueError('unexpected sample shape')
    with base.with_suffix('.trees').open('w') as out:
        print(len(rows), width, len(trees), file=out)
        for row in rows:
            print(*row, file=out)
        for tree in trees:
            write_tree(out, tree, rows)
    print(name, len(rows), 'rows,', width, 'features,', len(trees), 'trees')


if __name__ == '__main__':
    for dataset in ('airline', 'higgs'):
        prepare(dataset)
