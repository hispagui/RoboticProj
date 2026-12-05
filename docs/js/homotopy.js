// homotopy.js : port of maths/homotopy.py
// Topology of paths in the punctured plane R^2 \ {obstacles}.
// In the simulator, vertical pillars are the punctures: the tool path projected on the floor
// gets a word in the free group F_n (homotopy) and a winding vector in Z^n (homology).

// signed crossings of the upward vertical rays based at each obstacle, in the order they happen
function segmentCrossings([x0, y0], [x1, y1], obstacles) {
  const out = [];
  if (x0 === x1) return out;
  obstacles.forEach(([xk, yk], k) => {
    const t = (xk - x0) / (x1 - x0);
    if (!(t >= 0 && t < 1)) return;
    if (y0 + t * (y1 - y0) > yk) out.push([t, (x1 > x0 ? 1 : -1) * (k + 1)]);
  });
  return out.sort((a, b) => a[0] - b[0]).map((c) => c[1]);
}

// free reduction: cancel x x^-1
export function reduce(word) {
  const st = [];
  for (const l of word) (st.length && st[st.length - 1] === -l) ? st.pop() : st.push(l);
  return st;
}

export function reducedWord(path, obstacles) {
  const letters = [];
  for (let i = 0; i + 1 < path.length; i++) letters.push(...segmentCrossings(path[i], path[i + 1], obstacles));
  return reduce(letters);
}

export const areHomotopic = (a, b, obs) => reducedWord(a, obs).join() === reducedWord(b, obs).join();

export function wordToStr(word, names) {
  if (!word.length) return 'e';
  return word.map((l) => {
    const n = names ? names[Math.abs(l) - 1] : String.fromCharCode(97 + Math.abs(l) - 1);
    return l > 0 ? n : `${n}⁻¹`;
  }).join(' ');
}

// H1 = pi1^ab : net turns of the path around each obstacle
export function windingSignature(path, obstacles) {
  return obstacles.map(([xk, yk]) => {
    let total = 0;
    for (let i = 0; i + 1 < path.length; i++) {
      const a0 = Math.atan2(path[i][1] - yk, path[i][0] - xk);
      const a1 = Math.atan2(path[i + 1][1] - yk, path[i + 1][0] - xk);
      let d = a1 - a0;
      d = d - 2 * Math.PI * Math.floor((d + Math.PI) / (2 * Math.PI));
      total += d;
    }
    return total / (2 * Math.PI);
  });
}

export function abelianize(word, n) {
  const v = new Array(n).fill(0);
  for (const l of word) v[Math.abs(l) - 1] += l > 0 ? 1 : -1;
  return v;
}
