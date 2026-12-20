/* Integer bounds on K(N,t) from the general theorems linked by proofId.
 * No table lookup, witness, or instance-specific exclusion enters this envelope.
 * The catalogue domain is 1 <= t <= N. A null result means no applicable cap.
 */
(function () {
  'use strict';

  function bound(id, label, formula, proofId, compute) {
    return Object.freeze({
      id, label, formula, proofId,
      upper(n, t) {
        if (!Number.isSafeInteger(n) || !Number.isSafeInteger(t) || t < 1 || n < t) return null;
        const cap = compute(BigInt(n), BigInt(t));
        return cap === null ? null : Number(cap);
      }
    });
  }

  // The optimizing rectangular shift is 0 or 1, except that at even order
  // shift 2 also rules out a line when N = (r+1)^2 - 1.
  function packing(n, t, checkEquality) {
    const s = t % 2n, r = t / 2n, d = (r + 1n) * (r + 1n + s);
    if (n < d) return 0n;
    const out = n + 1n - s, cap = out / d;
    if (!checkEquality || out % d !== 0n) return cap;

    // research/general-bounds/proof.tex. At odd-order line saturation
    // rank t+1 itself must survive. Other channel roots cannot replace it.
    if (s && cap === 1n && r >= 1n) {
      return channelZero(n, r, s, t + 1n) ? cap : 0n;
    }
    if (s && n < 7n) return cap;
    if (r === 0n) return cap - 1n;
    for (let l = t + 1n; l <= n - s; l++) {
      if (channelZero(n, r, s, l)) return cap;
    }
    return cap - 1n;
  }

  // After removing a nonzero factor, the channel multiplier is the finite sum
  // 4F3(-r,r+2+s,-l,l+1 ; 2,s-N,N+2 ; 1) for parity s. For s=0 this follows
  // by summing (2a+1)(-a)_h(a+1)_h from a=h to r, which gives
  // (r+1)^2 (-r)_h(r+2)_h/(h+1). For s=1 see the odd-order polynomial proof.
  // Evaluate the nested term ratios backwards, clearing denominators exactly.
  function channelZero(n, r, s, l) {
    let numerator = 1n, denominator = 1n;
    for (let h = r - 1n; h >= 0n; h--) {
      const a = (h - r) * (h + r + 2n + s) * (h - l) * (h + l + 1n);
      denominator *= (h + 2n) * (h + s - n) * (h + n + 2n) * (h + 1n);
      numerator = denominator + a * numerator;
    }
    return numerator === 0n;
  }

  function inertia(id, label, proofId, minN, minT, divisor, offset) {
    const shift = (offset > 0 ? '+' : '') + offset;
    const formula = String.raw`${divisor}k\le N ${shift},\quad N\ge ${minN},\ t\ge ${minT}`;
    return bound(id, label, formula, proofId, (n, t) =>
      n >= minN && t >= minT ? (n + BigInt(offset)) / BigInt(divisor) : null);
  }

  const series = Object.freeze([
    bound('schmidt', 'Schmidt / Singleton', String.raw`k(t+1)\le N-t+1`,
      'paper-schmidt-bound', (n, t) => (n - t + 1n) / (t + 1n)),
    bound('gram', 'Spin-tensor Gram', String.raw`k(\lfloor t/2\rfloor+1)^2\le N+1`,
      'tensor-gram-bound', (n, t) => (n + 1n) / (t / 2n + 1n) ** 2n),
    bound('packing', 'Rectangular packing',
      String.raw`k\!\sum_{a=0}^{\lfloor(t-h)/2\rfloor}(h+2a+1)\le N-h+1,\quad 0\le h\le t`,
      'rectangular-tensor-bound', (n, t) => packing(n, t, false)),
    bound('saturation', 'Packing with equality test',
      String.raw`k\le B_{\rm pack}-\mathbf{1}_{\{\text{channel excludes equality}\}}`,
      'tensor-packing-saturation', (n, t) => packing(n, t, true)),
    bound('casimir', 'Strict Casimir',
      String.raw`k(A-N)\le A-1,\quad N<A=(t+1)(t+2)`,
      'pi-casimir', (n, t) => {
        const a = (t + 1n) * (t + 2n);
        return n < a ? (a - 1n) / (a - n) : null;
      }),
    bound('first-order', 'Spin 1 inertia', String.raw`3k\le\min(2N,N+3)`,
      'first-order-optimality', n => (n < 3n ? 2n * n : n + 3n) / 3n),
    inertia('inertia', 'Spin 3/2 inertia', 'ancilla-inertia-bound', 8, 2, 4, -2),
    inertia('spin-2', 'Spin 2 inertia', 'second-order-spin2-inertia', 4, 2, 5, 5),
    inertia('spin-5-2', 'Spin 5/2 inertia', 'third-order-spin5half-inertia', 19, 3, 6, -4),
    inertia('spin-3', 'Spin 3 cubic inertia', 'third-order-spin3-inertia', 6, 3, 7, 7),
    inertia('spin-3-quartic', 'Spin 3 quartic inertia', 'fourth-order-spin3-inertia', 16, 4, 7, -5),
    inertia('spin-9-2', 'Spin 9/2 inertia', 'fourth-order-spin9half-inertia', 9, 4, 10, 10),
    bound('complement', 'Rank-one complement',
      String.raw`k=0\quad(N=(r+1)^2+1,\ t\ge2r,\ r\ge1)`,
      'n17-sixth-order-complement', (n, t) => {
        const side = BigInt(Math.round(Math.sqrt(Number(n - 1n))));
        return side >= 2n && side * side === n - 1n && t >= 2n * (side - 1n) ? 0n : null;
      }),
    bound('odd-complement', 'Odd-size complement',
      String.raw`k=0\quad(N=2r+1,\ t\ge r,\ r\ge2)`,
      'pure-odd-complement-rank', (n, t) => n % 2n && n >= 5n && t >= n / 2n ? 0n : null)
  ]);

  function best(n, t) {
    let minimum = null;
    for (const curve of series) {
      const cap = curve.upper(n, t);
      if (cap !== null && (minimum === null || cap < minimum)) minimum = cap;
    }
    return minimum;
  }

  // Each pair of numerator shifts contributes the coefficient of z^n in a
  // Molien series. Restrict to characters guaranteed to reach the given order.
  const families = [[1,4,4,0,6],[1,4,4,2,4],[2,6,8,0,12],[2,6,8,4,8],
                    [3,8,12,0,18],[3,8,12,6,12],[5,12,20,0,30]];
  function molien(n,t){
    let best=0;
    for(const [order,a,b,...shifts] of families)if(order>=t){
      let dim=0;
      for(const h of shifts)for(let r=n-h;r>=0;r-=a)if(r%b===0)dim++;
      best=Math.max(best,dim);
    }
    return best||null;
  }
  const lowerSeries = Object.freeze([
    {id:'construction',label:'First & second order',proofId:'general-second-order-constructions',
     formula:String.raw`K(N,2)\ge\max\!\left(\left\lfloor\frac{N+3}{9}\right\rfloor,\left\lfloor\frac{N-1}{8}\right\rfloor\right),\quad N\ge 6`,
     lower:(n,t)=>t===1 && n>=4?Math.floor(n/3)+1:t===2 && n>=6?Math.max(Math.floor((n+3)/9),Math.floor((n-1)/8)):null},
    {id:'molien',label:'Molien subspaces',proofId:'molien-constructions',
     formula:String.raw`K(N,t)\ge\max_{t_G\ge t,\chi}\dim \mathcal C_{G,\chi}(N)`,lower:molien}
  ]);

  const api = Object.freeze({series, best, lowerSeries});
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  if (typeof window !== 'undefined') window.ACBounds = api;
})();
