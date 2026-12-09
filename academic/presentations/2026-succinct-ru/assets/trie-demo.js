(() => {
  // Breadth-first order: parent, incoming label, x, y.
  const nodes = [[-1,'',206,18],[0,'К',206,66],[1,'И',110,119],[1,'О',302,119],
    [2,'П',58,178],[2,'Т',162,178],[3,'М',248,178],[3,'Т',356,178],[4,'А',58,225]];
  const buttons = document.querySelectorAll('#trie-words button');
  const tree = document.getElementById('trie-tree');
  function show(word) {
    const path = [0];
    for (const letter of word) path.push(nodes.findIndex(([p,c]) => p === path.at(-1) && c === letter));
    const marked = (v, s) => path.includes(v) ? `<mark>${s}</mark>` : s;
    tree.innerHTML = nodes.slice(1).map(([p,c,x,y],i) => {
      const [,,px,py] = nodes[p], active = path.includes(i+1);
      const dx = x-px, dy = y-py, offset = (dx < 0 ? -18 : 18) / Math.hypot(dx,dy);
      return `<line x1="${px}" y1="${py}" x2="${x}" y2="${y}" stroke="${active?'#ad5011':'#86979d'}" stroke-width="${active?4:2}"/><text x="${(x+px)/2+dy*offset}" y="${(y+py)/2-dx*offset}" text-anchor="middle" dominant-baseline="central" font-size="18" fill="${active?'#903f10':'#143642'}">${c}</text>`;
    }).join('') + nodes.map(([,,x,y],v) => `<circle cx="${x}" cy="${y}" r="14" fill="${path.includes(v)?'#ffe3bd':'#ebf7fa'}" stroke="#1d6f8c"/><text x="${x}" y="${y+5}" text-anchor="middle" font-size="16">${v}</text>`).join('');
    tree.setAttribute('aria-label', `${word}: ${path.join(' → ')}`);
    document.getElementById('trie-bits').innerHTML = nodes.map((_,p) => {
      const ones = '1'.repeat(nodes.filter(([parent]) => parent === p).length);
      return `<span style="display:inline-grid;text-align:right"><small style="font-size:.65em;color:#1d6f8c">${p}</small><span>${ones}${marked(p,'0')}</span></span>`;
    }).join(' ');
    document.getElementById('trie-labels').innerHTML = nodes.slice(1).map(([,c],i) => marked(i+1,c)).join(' ');
    for (const b of buttons) {
      const active = b.textContent === word;
      b.setAttribute('aria-pressed',String(active));
      b.style.cssText = `font:inherit;cursor:pointer;padding:.1em .5em;border:1px solid #1d6f8c;border-radius:.2em;background:${active?'#ffe3bd':'#ebf7fa'}`;
    }
  }
  const choose = demoSteps(tree, Array.from(buttons, b => b.textContent), show);
  for (const b of buttons) b.onclick = () => choose(b.textContent);
})();
