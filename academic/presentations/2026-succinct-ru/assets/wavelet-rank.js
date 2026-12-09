(() => {
  const word = 'КОЛМОГОРОВ';
  // Coordinates use the viewBox of the shared layout diagram.
  const nodes = {
    '': [90, 72, '1011010101', 181], '1': [152, 136, '001111', 213],
    '10': [80, 200, '01', 245], '11': [245, 200, '0011', 277],
    '110': [192, 264, '01', 309], '111': [298, 264, '01', 341],
    '0': [30, 136, 'О'], '100': [42, 264, 'К'], '101': [118, 264, 'Л'],
    '1100': [166, 328, 'М'], '1101': [218, 328, 'Г'],
    '1110': [272, 328, 'Р'], '1111': [324, 328, 'В']
  };
  const choices = document.getElementById('rank-choices');
  function select(index) {
    let path = '', pos = index, marks = '';
    const steps = [];
    while (nodes[path].length === 4) {
      const [x, y, bits, row] = nodes[path];
      const bit = bits[pos];
      const rank = [...bits.slice(0, pos)].filter(b => b === bit).length;
      steps.push(`rank${bit === '0' ? '₀' : '₁'}(${pos}) = ${rank}`);
      marks += `<rect x="${708 + 28 * pos}" y="${row - 23}" width="23" height="28" rx="4"/>`;
      path += bit;
      const [nx, ny] = nodes[path];
      const angle = Math.atan2(ny - y, nx - x);
      const radius = nodes[path].length === 4 ? 10 : 18;
      marks += `<line x1="${x + 10 * Math.cos(angle)}" y1="${y + 10 * Math.sin(angle)}" x2="${nx - radius * Math.cos(angle)}" y2="${ny - radius * Math.sin(angle)}"/>`;
      pos = rank;
    }
    const [x, y, letter] = nodes[path];
    document.getElementById('rank-marks').innerHTML = marks + `<circle cx="${x}" cy="${y}" r="19"/>`;
    document.getElementById('rank-result').textContent = `${steps.join(' → ')} → ${letter}`;
    Array.from(choices.children).forEach((button, i) => {
      button.setAttribute('aria-pressed', String(i === index));
      button.style.background = i === index ? '#ffe3bd' : '#ebf7fa';
    });
  }
  Array.from(word).forEach((letter, i) => {
    const button = document.createElement('button');
    button.type = 'button';
    button.style.cssText = 'font:inherit;color:#143642;border:1px solid #1d6f8c;border-radius:.2em;padding:.1em .35em;cursor:pointer';
    const position = document.createElement('small');
    position.style.display = 'block';
    position.textContent = i;
    button.append(position, letter);
    button.setAttribute('aria-label', `Позиция ${i}: ${letter}`);
    button.onclick = () => chooseRank(i);
    choices.append(button);
  });
  const chooseRank = demoSteps(choices, Array.from(word, (_, i) => i), select);

  const buttons = [];
  const renderSelect = [];
  for (const letter of new Set(word)) {
    const group = document.createElement('div');
    const label = document.createElement('div');
    label.textContent = letter;
    group.append(label);
    group.style.whiteSpace = 'nowrap';
    document.getElementById('select-choices').append(group);
    const leaf = Object.keys(nodes).find(p => nodes[p][2] === letter);
    const count = [...word].filter(c => c === letter).length;
    for (let k = 0; k < count; ++k) {
      const button = document.createElement('button');
      button.type = 'button';
      button.style.cssText = choices.children[0].style.cssText;
      button.textContent = k;
      button.setAttribute('aria-label', `${letter}, вхождение с индексом ${k}`);
      group.append(button);
      buttons.push(button);
      const render = () => {
        let pos = k, path = leaf;
        const [lx, ly] = nodes[path];
        let marks = `<circle cx="${lx}" cy="${ly}" r="19"/>`;
        const steps = [];
        while (path) {
          const [x, y] = nodes[path];
          const bit = path.slice(-1);
          path = path.slice(0, -1);
          const [px, py, bits, row] = nodes[path];
          const hits = [...bits].map((b, i) => b === bit ? i : -1).filter(i => i >= 0);
          steps.push(`select${bit === '0' ? '₀' : '₁'}(${pos}) = ${hits[pos]}`);
          pos = hits[pos];
          const a = Math.atan2(py - y, px - x), r = path + bit === leaf ? 18 : 10;
          marks += `<line x1="${x+r*Math.cos(a)}" y1="${y+r*Math.sin(a)}" x2="${px-10*Math.cos(a)}" y2="${py-10*Math.sin(a)}"/>`;
          marks += `<rect x="${708 + 28 * pos}" y="${row - 23}" width="23" height="28" rx="4"/>`;
        }
        document.getElementById('select-marks').innerHTML = marks + `<rect x="${369 + 64 * pos}" y="44" width="62" height="60" rx="4"/>`;
        document.getElementById('select-result').textContent = `${steps.join(' → ')} → индекс ${pos}`;
        for (const b of buttons) {
          b.setAttribute('aria-pressed', String(b === button));
          b.style.background = b === button ? '#ffe3bd' : '#ebf7fa';
        }
      };
      renderSelect.push(render);
      const index = buttons.length - 1;
      button.onclick = () => chooseSelect(index);
      button.setAttribute('aria-pressed', 'false');
    }
  }
  const chooseSelect = demoSteps(buttons[0], buttons.map((_, i) => i), i => renderSelect[i]());
})();
