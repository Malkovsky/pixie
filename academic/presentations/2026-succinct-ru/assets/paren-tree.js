(() => {
  const nodes = presentationTree, starts = [], bp = [], dfuds = ['('];
  function visit(v) {
    const children = nodes[v][2];
    starts[v] = [bp.length, dfuds.length];
    bp.push('(');
    dfuds.push(...'('.repeat(children.length), ')');
    children.forEach(visit);
    bp.push(')');
  }
  visit(0);
  const svg = document.getElementById('paren-tree');
  const edges = nodes.flatMap(([x,y,kids]) => kids.map(k =>
    `<line x1="${x}" y1="${y}" x2="${nodes[k][0]}" y2="${nodes[k][1]}" stroke="#1d6f8c" stroke-width="2"/>`));
  svg.innerHTML = edges.join('') + nodes.map(([x,y],v) =>
    `<g data-v="${v}" role="button" tabindex="0" aria-label="Вершина ${v}" style="cursor:pointer"><circle cx="${x}" cy="${y}" r="19" stroke="#1d6f8c"/><text x="${x}" y="${y+6}" text-anchor="middle" font-size="16">${v}</text></g>`).join('');
  function show(v) {
    const ranges = [bp, dfuds].map((seq, encoding) => {
      const s = starts[v][encoding];
      let e = s, delta = 0;
      do { delta += seq[e++] === '(' ? 1 : -1; } while (delta !== -encoding);
      const cells = [];
      for (let p = 0; p < seq.length;) {
        const owner = starts.findIndex(start => start[encoding] === p);
        const len = encoding && owner >= 0 ? nodes[owner][2].length + 1 : 1;
        const label = owner < 0 ? '&nbsp;' : owner;
        const bg = p >= s && p < e ? '#ffe3bd' : 'transparent';
        const selected = encoding ? owner === v : p === s || p === e - 1;
        const frame = selected ? 'outline:2px solid #ad5011;outline-offset:-2px;border-radius:3px;' : '';
        cells.push(`<span style="display:inline-grid;grid-template-columns:repeat(${len},1ch);text-align:center"><span style="grid-column:-2 / -1;font-size:.65em;color:#1d6f8c">${label}</span><span style="grid-column:1 / -1;grid-row:2;background:${bg};${frame}">${seq.slice(p,p+len).join('')}</span></span>`);
        p += len;
      }
      document.getElementById(encoding ? 'dfuds-code' : 'bp-code').innerHTML =
        `<span style="display:inline-flex;white-space:nowrap">${cells.join('')}</span>`;
      return [s,e];
    });
    const [s,e] = ranges[0];
    svg.querySelectorAll('[data-v]').forEach(g => {
      const i = Number(g.dataset.v);
      g.firstElementChild.setAttribute('fill', i === v ? '#efb96d' : starts[i][0] >= s && starts[i][0] < e ? '#ffe3bd' : '#ebf7fa');
      g.setAttribute('aria-pressed', String(i === v));
    });
  }
  svg.onclick = svg.onkeydown = event => {
    const g = event.target.closest('[data-v]');
    if (!g || (event.type === 'keydown' && !['Enter',' '].includes(event.key))) return;
    event.preventDefault(); event.stopPropagation(); choose(Number(g.dataset.v));
  };
  const choose = demoSteps(svg, nodes.map((_, i) => i), show);
})();
