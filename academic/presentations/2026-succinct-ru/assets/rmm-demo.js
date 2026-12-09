(() => {
  const bp = v => '(' + presentationTree[v][2].map(bp).join('') + ')';
  const text = '(' + bp(0) + bp(1) + bp(3) + '()' + ')', E = [0];
  for (const c of text) E.push(E.at(-1) + (c === '(' ? 1 : -1));
  const block = 4;
  const leaves = [];
  function build(a, b, x, y, width) {
    const l = a * block, r = Math.min(b * block, text.length);
    const values = E.slice(l+1,r+1).map(h => h-E[l]);
    const n = {l,r,x,y,sum:E[r]-E[l],min:Math.min(...values),max:Math.max(...values)};
    if (b-a > 1) {
      const step = (b-a)/3;
      n.children = [0,1,2].map(i => build(a+i*step,a+(i+1)*step,x+(i-1)*width/3,y+80,width/3));
      for (const child of n.children) child.parent = n;
    } else leaves[a] = n;
    return n;
  }
  const root = build(0,text.length/block,450,32,900);
  const input = document.getElementById('rmm-input');
  function show(p) {
    const target = E[p], skipped = [], visited = new Set();
    function scan(start,end) {
      for (let j=start; j<end; j++) if (E[j+1] === target) return j;
      return -1;
    }
    function search(n) {
      if (target < E[n.l]+n.min || target > E[n.l]+n.max) {
        skipped.push(n); return -1;
      }
      visited.add(n);
      if (n.children) {
        for (const c of n.children) { const j = search(c); if (j >= 0) return j; }
      } else {
        return scan(n.l,n.r);
      }
      return -1;
    }
    let node = leaves[Math.floor(p/block)];
    visited.add(node);
    let q = scan(p,node.r);
    while (q < 0 && node.parent) {
      const parent = node.parent;
      visited.add(parent);
      for (const sibling of parent.children.slice(parent.children.indexOf(node)+1)) {
        q = search(sibling);
        if (q >= 0) break;
      }
      node = parent;
    }
    function draw(n) {
      const fill = skipped.includes(n) ? '#ddd9d2' : visited.has(n) ? '#ffe3bd' : '#ebf7fa';
      const fragment = n.children ? '' : `<text x="${n.x}" y="${n.y+32}" font-family="monospace">${text.slice(n.l,n.r)}</text>`;
      const children = (n.children || []).map(c => `<line x1="${n.x}" y1="${n.y+22}" x2="${c.x}" y2="${c.y-23}" stroke="#1d6f8c"/>${draw(c)}`).join('');
      return `${children}<g text-anchor="middle" fill="#143642" font-size="17"><rect x="${n.x-47}" y="${n.y-23}" width="94" height="${n.children ? 45 : 61}" rx="6" fill="${fill}" stroke="#1d6f8c"/><text x="${n.x}" y="${n.y-5}">[${n.l}, ${n.r})</text><text x="${n.x}" y="${n.y+14}">(${n.sum}, ${n.min}, ${n.max})</text>${fragment}</g>`;
    }
    document.getElementById('rmm-view').innerHTML = draw(root);
    Array.from(input.children).forEach((el,i) => {
      el.style.background = i===p || i===q ? '#ffe3bd' : 'transparent';
      if (text[i]==='(') el.setAttribute('aria-pressed',String(i===p));
    });
  }
  Array.from(text).forEach((c,i) => {
    const el = document.createElement(c==='(' ? 'button' : 'span');
    el.style.cssText='display:inline-grid;text-align:center;min-width:0;padding:0;border:0;color:#143642;font:inherit';
    el.textContent = c;
    if(c==='('){el.type='button'; el.style.cursor='pointer'; el.setAttribute('aria-label',`Найти парную скобку для позиции ${i}`); el.onclick=()=>choose(i);}
    input.append(el);
  });
  const openings = Array.from(text).flatMap((c,i) => c === '(' ? [i] : []);
  const choose = demoSteps(input, openings, show);
})();
