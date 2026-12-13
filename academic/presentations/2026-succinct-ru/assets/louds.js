(() => {
  const nodes = presentationTree;
  const groups = nodes.map(n => '1'.repeat(n[2].length) + '0');
  const bits = groups.join('');
  const positions = bit => [...bits].flatMap((b,i) => b === bit ? [i] : []);
  const zeros = positions('0'), ones = positions('1');
  const panel = document.getElementById('louds-bits');
  const tree = document.getElementById('louds-tree');
  function show(v) {
    const s = v ? zeros[v-1]+1 : 0, e = zeros[v];
    const parent = v ? zeros.filter(i => i < ones[v-1]).length : null;
    const first = 1 + ones.filter(i => i < s).length;
    const children = Array.from({length:e-s}, (_,j) => first+j);
    const color = i => i === v ? '#ffe3bd' : '#ebf7fa';
    const edges = nodes.flatMap(([x,y,kids],i) => kids.map(k =>
      `<line x1="${x}" y1="${y}" x2="${nodes[k][0]}" y2="${nodes[k][1]}" stroke="${i===v ? '#ad5011' : '#1d6f8c'}" stroke-width="${i===v ? 4 : 2}"/>`));
    tree.innerHTML = edges.join('') + nodes.map(([x,y],i) =>
      `<g data-v="${i}" style="cursor:pointer"><circle cx="${x}" cy="${y}" r="19" fill="${color(i)}" stroke="${children.includes(i) ? '#ad5011' : '#1d6f8c'}"/><text x="${x}" y="${y+6}" text-anchor="middle" font-size="16">${i}</text></g>`).join('');
    Array.from(panel.children).forEach((b,i) => {
      b.style.background = color(i);
      b.setAttribute('aria-pressed', String(v===i));
    });
    document.getElementById('louds-result').textContent = `Вершина ${v}: степень ${e-s}, родитель: ${parent ?? 'нет'}, дети: ${children.join(', ') || 'нет'}.`;
  }
  groups.forEach((g,i) => {
    const b = document.createElement('button');
    b.type = 'button'; b.textContent = g;
    b.style.cssText = 'font: .85em monospace;color:#143642;border:1px solid #1d6f8c;border-radius:4px;padding:.2em;cursor:pointer';
    b.setAttribute('aria-label', `Вершина ${i}: ${g}`);
    b.onclick = () => choose(i);
    panel.append(b);
  });
  tree.onclick = event => {
    const node = event.target.closest('[data-v]');
    if (node) choose(Number(node.dataset.v));
  };
  const choose = demoSteps(tree, nodes.map((_, i) => i), show);
})();
