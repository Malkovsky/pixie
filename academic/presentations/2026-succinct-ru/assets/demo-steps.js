// Invisible Reveal fragments let the clicker and mouse share one step index.
function demoSteps(container, values, draw) {
  const slide = container.closest('section');
  const deck = slide.closest('.reveal');
  const markers = values.slice(1).map((_, i) => {
    const marker = document.createElement('span');
    marker.className = 'fragment';
    marker.style.display = 'none';
    marker.setAttribute('aria-hidden', 'true');
    marker.dataset.fragmentIndex = i;
    slide.append(marker);
    return marker;
  });
  function sync() {
    if (window.Reveal?.getCurrentSlide() === slide) {
      draw(values[markers.filter(m => m.classList.contains('visible')).length]);
    }
  }
  for (const event of ['ready', 'slidechanged', 'fragmentshown', 'fragmenthidden']) {
    deck.addEventListener(event, sync);
  }
  draw(values[0]);
  return value => {
    const index = values.indexOf(value);
    if (window.Reveal?.getCurrentSlide() === slide) {
      const {h, v} = Reveal.getIndices(slide);
      Reveal.slide(h, v, Math.max(0, index) - 1);
    }
    draw(value);
  };
}
