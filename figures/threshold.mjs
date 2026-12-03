// Run from the repository root: node figures/threshold.mjs
// Node.js 18+; built-in modules only. The generator always writes beside itself.
import { writeFileSync } from 'node:fs';

function makeFigure() {
  const parts = [
    '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="410" viewBox="0 0 1000 410" role="img" aria-labelledby="title desc">',
    '<title id="title">Closed chambers and convergence of six wall directions</title>',
    '<desc id="desc">Left, one tetrahedral chamber of the seven-direction cubic wall pattern. Right, the exact fourth-moment error decreases along the six-direction Fibonacci sequence on a logarithmic vertical scale. A dashed line marks the five-direction lower bound.</desc>',
    '<rect width="1000" height="410" fill="white"/>',
    '<g font-family="system-ui, sans-serif" fill="#1b363a">',
  ];
  const coord = x => Number(x.toFixed(2));
  function line(x1, y1, x2, y2, attributes) {
    parts.push(`<line x1="${coord(x1)}" y1="${coord(y1)}" x2="${coord(x2)}" y2="${coord(y2)}" ${attributes}/>`);
  }
  function label(x, y, value, attributes = '') {
    parts.push(`<text x="${coord(x)}" y="${coord(y)}" ${attributes}>${value}</text>`);
  }
  function circle(x, y, radius, color) {
    parts.push(`<circle cx="${coord(x)}" cy="${coord(y)}" r="${radius}" fill="${color}"/>`);
  }
  function project([x, y, z]) {
    return [147 + 180*x - 83*y, 247 + 23*x + 53*y - 145*z];
  }
  function polyline(points, attributes) {
    const list = points.map(pair => pair.map(coord).join(',')).join(' ');
    parts.push(`<polyline points="${list}" ${attributes}/>`);
  }

  label(30, 35, 'One enclosed cell', 'font-size="22" font-weight="700"');
  label(30, 62, 'Seven wall directions in a cubic period', 'font-size="15" fill="#527074"');
  label(475, 35, 'Six directions approach the target', 'font-size="22" font-weight="700"');
  label(475, 62, 'Fourth-moment error of periodic Fibonacci designs', 'font-size="15" fill="#527074"');

  // Every cube edge differs in precisely one coordinate.
  for (let a = 0; a < 8; a++) {
    const vertex = [a & 1, (a >> 1) & 1, (a >> 2) & 1];
    for (let axis = 0; axis < 3; axis++) {
      if (vertex[axis] === 1) continue;
      const other = vertex.slice();
      other[axis] = 1;
      line(...project(vertex), ...project(other), 'stroke="#c5d0d0" stroke-width="1.3"');
    }
  }
  const vertices = [[0,0,0], [1,0,0], [.5,.5,0], [.5,0,.5]].map(project);
  const faces = [
    [[0,1,2], '#8bc3bd'], [[0,1,3], '#b2d9d2'],
    [[2,1,3], '#9bcbc3'], [[0,2,3], '#d7eeea'],
  ];
  for (const [indices, color] of faces) {
    const points = indices.map(i => vertices[i]);
    polyline([...points, points[0]], `fill="${color}" fill-opacity=".78" stroke="#256968" stroke-width="1.3"`);
  }
  for (let a = 0; a < vertices.length; a++) {
    for (let b = a + 1; b < vertices.length; b++) {
      line(...vertices[a], ...vertices[b], 'stroke="#256968" stroke-width="1.6"');
    }
  }
  const names = [['O',-18,7], ['X',8,4], ['U',-10,20], ['V',6,-7]];
  vertices.forEach(([x, y], i) => {
    circle(x, y, 3.6, '#155650');
    const [name, dx, dy] = names[i];
    label(x + dx, y + dy, name, 'font-size="15" font-weight="700"');
  });
  label(30, 354, 'O = (0, 0, 0)      X = (1, 0, 0)', 'xml:space="preserve" font-size="14"');
  label(30, 378, 'U = (½, ½, 0)      V = (½, 0, ½)', 'xml:space="preserve" font-size="14"');

  // Numerator and denominator are exact integers for all ratios used below.
  // Floating-point arithmetic is used only when positioning the SVG marks.
  const data = [];
  let p = 2n, q = 1n;
  for (let i = 0; i < 8; i++) {
    const diff = p**4n - 3n*p*p*q*q + q**4n;
    const denom = 5n * (p*p + q*q)**2n;
    data.push({ratio: `${p}:${q}`, error: Number(diff < 0n ? -diff : diff) / Number(denom)});
    [p, q] = [p+q, p];
  }
  const left = 559, right = 965, top = 89, bottom = 312;
  const upper = Math.log10(.25), lower = -5;
  const yAt = value => top + (upper - Math.log10(value)) * (bottom - top) / (upper - lower);
  const xAt = index => left + 13 + index * (right - left - 26) / (data.length - 1);
  const ticks = [[.1,'10⁻¹'], [.01,'10⁻²'], [.001,'10⁻³'], [.0001,'10⁻⁴'], [.00001,'10⁻⁵']];
  for (const [value, name] of ticks) {
    const y = yAt(value);
    line(left, y, right, y, 'stroke="#dce7e7" stroke-width="1"');
    label(left - 9, y + 4, name, 'text-anchor="end" font-size="12"');
  }
  line(left, top, left, bottom, 'stroke="#79908f"');
  line(left, bottom, right, bottom, 'stroke="#79908f"');
  const floorY = yAt(2 / 15);
  line(left, floorY, right, floorY, 'stroke="#8f6135" stroke-width="1.7" stroke-dasharray="6 5"');
  label(right - 2, floorY - 8, 'Lower bound for five directions', 'font-size="12" text-anchor="end" fill="#855a30"');
  const marks = data.map(({error}, i) => [xAt(i), yAt(error)]);
  polyline(marks, 'fill="none" stroke="#146e69" stroke-width="2.6"');
  marks.forEach(([x, y], i) => {
    circle(x, y, 4, '#146e69');
    line(x, bottom, x, bottom + 4, 'stroke="#79908f"');
    label(x, bottom + 21, data[i].ratio, 'font-size="12" text-anchor="middle"');
  });
  label(492, 208, 'Operator-norm error', 'font-size="13" text-anchor="middle" transform="rotate(-90 492 208)"');
  label((left + right)/2, 357, 'Ratio of integer normal components', 'font-size="13" text-anchor="middle"');
  label(475, 388, 'The seven-direction design has zero error.', 'font-size="14"');
  parts.push('</g>', '</svg>', '');
  return parts.join('\n');
}

writeFileSync(new URL('threshold.svg', import.meta.url), makeFigure(), 'utf8');
