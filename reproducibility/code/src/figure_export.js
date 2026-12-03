(() => {
  const svgNS = 'http://www.w3.org/2000/svg';

  function download(url, name) {
    const link = document.createElement('a');
    link.href = url;
    link.download = name;
    document.body.append(link);
    link.click();
    link.remove();
  }

  function printFigure(source, name) {
    const output = window.open('', '_blank');
    if (!output) throw new Error('Allow pop-ups to save this figure as a PDF.');
    const doc = output.document;
    doc.title = name;
    const styles = doc.createElement('style');
    doc.head.append(styles);
    const image = doc.createElement('img');
    image.alt = name;
    doc.body.append(image);
    image.src = source;
    image.decode().then(() => {
      const scale = Math.min(260 / image.naturalWidth, 270 / image.naturalHeight);
      const width = Math.round(image.naturalWidth * scale * 100) / 100;
      const height = Math.round(image.naturalHeight * scale * 100) / 100;
      styles.textContent = `
        @page { size: ${width + 12}mm ${height + 12}mm; margin: 6mm; }
        html, body { margin: 0; padding: 0; }
        img { display: block; width: ${width}mm; height: ${height}mm; }
      `;
      output.focus();
      output.print();
    }).catch(() => {
      doc.body.textContent = 'The figure could not be loaded.';
    });
  }

  function element(parent, kind, attrs, label) {
    const node = document.createElementNS(svgNS, kind);
    for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
    if (label !== undefined) node.textContent = label;
    parent.append(node);
    return node;
  }

  function drawForest(svg, cell, track, x, y, width) {
    const color = cell.querySelector('.forest-point')?.style.backgroundColor ||
      (track.classList.contains('forest-rna') ? '#19796d' : '#285994');
    const left = x + 5;
    const right = x + width - 5;
    const position = value => left + (right - left) * parseFloat(value) / 100;
    const line = (x1, x2, stroke) => element(svg, 'line', {x1, x2, y1:y, y2:y, stroke});
    if (track.classList.contains('forest-axis')) {
      const anchors = ['start', 'middle', 'end'];
      Array.from(track.children).forEach((tick, i) => element(svg, 'text', {
        x: left + (right - left) * i / 2, y, 'text-anchor': anchors[i],
      }, tick.textContent));
      return;
    }
    line(left, right, '#e5e9ec');
    const zero = position('50%');
    element(svg, 'line', {x1:zero, x2:zero, y1:y-8, y2:y+8, stroke:'#a9b1b7'});
    const interval = track.querySelector('.forest-interval');
    if (interval) {
      line(position(interval.style.left), position(parseFloat(interval.style.left) +
        parseFloat(interval.style.width)), color);
    }
    const point = track.querySelector('.forest-point');
    if (point) element(svg, 'rect', {x:position(point.style.left)-3, y:y-3, width:6, height:6, fill:color});
  }

  function tableSvg(table, name, note) {
    const rows = Array.from(table.rows);
    const widths = Array.from(rows[0].cells, cell => Math.max(28, Math.ceil(cell.getBoundingClientRect().width)));
    const heights = rows.map(row => Math.max(23, Math.ceil(row.getBoundingClientRect().height)));
    const top = note ? 55 : 37;
    const width = widths.reduce((sum, value) => sum + value, 0) + 24;
    const height = heights.reduce((sum, value) => sum + value, 0) + top + 12;
    const svg = document.createElementNS(svgNS, 'svg');
    for (const [key, value] of Object.entries({
      width, height, viewBox:`0 0 ${width} ${height}`,
      'font-family':'Arial, sans-serif', 'font-size':11, fill:'#17232d',
    })) svg.setAttribute(key, value);
    element(svg, 'title', {}, name);
    element(svg, 'rect', {width, height, fill:'#fff'});
    element(svg, 'text', {x:12, y:23, 'font-size':15, 'font-weight':700}, name);
    if (note) element(svg, 'text', {x:12, y:43, fill:'#445463'}, note);
    let y = top;
    rows.forEach((row, ri) => {
      let x = 12;
      let col = 0;
      const h = heights[ri];
      for (const cell of row.cells) {
        const w = widths.slice(col, col + cell.colSpan).reduce((sum, value) => sum + value, 0);
        const mark = cell.querySelector('a, button');
        const style = getComputedStyle(mark || cell);
        const background = style.backgroundColor;
        const fill = background === 'rgba(0, 0, 0, 0)' ? (cell.tagName === 'TH' ? '#f2f5f6' : '#fff') : background;
        const groupStart = row.classList.contains('cell-start');
        element(svg, 'rect', {x, y, width:w, height:h, fill, stroke:'#fff'});
        if (groupStart) element(svg, 'line', {x1:x, x2:x+w, y1:y, y2:y, stroke:'#c2c9ce'});
        const track = cell.querySelector('.forest-track, .forest-axis');
        const label = cell.textContent.trim().replace(/\s+/g, ' ');
        if (track) drawForest(svg, cell, track, x, y + h / 2, w);
        else if (label) {
          const rotated = cell.classList.contains('rotate');
          const leftAligned = col === 0;
          const tx = leftAligned ? x + 5 : x + w / 2;
          const ty = rotated ? y + h - 6 : y + h / 2;
          const attrs = {x:tx, y:ty, fill:style.color, 'dominant-baseline':'central',
            'text-anchor':leftAligned || rotated ? 'start' : 'middle'};
          if (rotated) attrs.transform = `rotate(-90 ${tx} ${ty})`;
          if (cell.tagName === 'TH') attrs['font-weight'] = 600;
          element(svg, 'text', attrs, label);
        }
        x += w;
        col += cell.colSpan;
      }
      y += h;
    });
    return URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(svg)], {type:'image/svg+xml'}));
  }

  async function plotlyImage(plotly, plot) {
    if (!plotly || !plot?._fullLayout) throw new Error('Wait for the interactive figure to finish loading.');
    const {width, height} = plot._fullLayout;
    const viewport = plot._fullLayout.scene?._scene;
    const camera = viewport?.getCamera?.();
    if (camera) {
      // Plotly's exported clone reads the input layout, which may lag an in-progress drag.
      plot.layout.scene.camera = camera;
    }
    return plotly.toImage(plot, {format:'svg', width, height});
  }

  let requestCount = 0;
  function frameSvg(frame) {
    try {
      const view = frame.contentWindow;
      if (view.Plotly) return plotlyImage(view.Plotly, view.document.querySelector('.js-plotly-plot'));
    } catch { /* A local file iframe may use an opaque origin. */ }
    return new Promise((resolve, reject) => {
      const source = frame.contentWindow;
      const request = ++requestCount;
      const send = () => source.postMessage({type:'dashboard-figure-request', request}, '*');
      const retry = setInterval(send, 600);
      const timeout = setTimeout(() => finish(() => reject(new Error('The interactive figure did not respond.'))), 12000);
      function finish(callback) {
        clearInterval(retry);
        clearTimeout(timeout);
        window.removeEventListener('message', receive);
        callback();
      }
      function receive(event) {
        const {type, request: reply, svg, error} = event.data || {};
        if (event.source !== source || type !== 'dashboard-figure-response' || reply !== request) return;
        if (svg?.startsWith('data:image/svg+xml')) finish(() => resolve(svg));
        else if (error) finish(() => reject(new Error(error)));
      }
      window.addEventListener('message', receive);
      send();
    });
  }

  // Reports with too few complete samples contain an explanation instead of a plot.
  if (window.parent !== window && !window.Plotly && !document.querySelector('[data-figure-export]')) {
    window.parent.postMessage({type:'dashboard-figure-unavailable'}, '*');
  }

  // The offline Plotly bundle loads this script in interactive PCA documents.
  let activeRequest;
  window.addEventListener('message', async event => {
    if (event.data?.type === 'dashboard-figure-unavailable') {
      for (const frame of document.querySelectorAll('.condition-panel iframe, .compare-card iframe, .viewer iframe')) {
        if (frame.contentWindow !== event.source) continue;
        frame.closest('.condition-panel, .compare-card, .viewer')
          ?.querySelector('button[data-figure-export="svg"]')?.setAttribute('hidden', '');
      }
      return;
    }
    if (event.source !== window.parent || event.data?.type !== 'dashboard-figure-request') return;
    const {request} = event.data;
    const respond = data => event.source.postMessage({type:'dashboard-figure-response', request, ...data}, '*');
    const plot = document.querySelector('.js-plotly-plot');
    if (!plot && !window.Plotly) {
      respond({error:'No PCA figure was generated for this result.'});
      return;
    }
    if (!plot?._fullLayout || activeRequest === request) return;
    activeRequest = request;
    try {
      respond({svg:await plotlyImage(window.Plotly, plot)});
    } catch (error) {
      respond({error:error.message});
    } finally {
      activeRequest = undefined;
    }
  });

  document.addEventListener('click', async event => {
    const button = event.target.closest('button[data-figure-export]');
    if (!button) return;
    const title = button.dataset.figureTitle || 'Figure';
    const name = (button.dataset.figureName || title).replace(/[^\w.-]+/g, '_').slice(0, 190);
    const label = button.textContent;
    try {
      if (button.dataset.figureExport === 'pdf') {
        printFigure(new URL(button.dataset.figurePath, location.href).href, name);
        return;
      }
      button.disabled = true;
      button.textContent = 'Preparing SVG…';
      if (button.dataset.figureTable) {
        const table = document.querySelector(button.dataset.figureTable);
        if (!table?.rows.length) throw new Error('There are no results to export.');
        const url = tableSvg(table, title, button.dataset.figureNote);
        download(url, name + '.svg');
        setTimeout(() => URL.revokeObjectURL(url), 10000);
      } else {
        const frame = button.closest('.condition-panel, .compare-card, .viewer')?.querySelector('iframe');
        if (!frame) throw new Error('The interactive figure is unavailable.');
        download(await frameSvg(frame), name + '.svg');
      }
    } catch (error) {
      window.alert(error.message);
    } finally {
      button.disabled = false;
      button.textContent = label;
    }
  });
})();
