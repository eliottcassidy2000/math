import assert from 'node:assert/strict'

const N = 200050, least = new Int32Array(N + 1)
for (let p = 2; p <= N; ++p) if (!least[p])
  for (let n = p; n <= N; n += p) if (!least[n]) least[n] = p
let cases = 0, sites = 0, maxSlip = 0
for (const X of [500, 2000, 10000, 50000, 100000])
for (const H of [[0,2], [0,6], [0,2,6], [0,4,6,10]])
for (const d of [0,.01,.04,1/12]) {
  const Y = 2*X + H.at(-1), z = Y**(.5-d)
  let A = 0, R = 0
  const keyed = H.map(() => new Map())
  for (let n = X+1; n <= 2*X; ++n) {
    sites++
    const prime = H.every(h => least[n+h] === n+h)
    const rough = H.every(h => least[n+h] > z)
    if (prime) { assert(rough); A++ }
    if (!rough) continue
    R++
    if (prime) continue
    const i = H.findIndex(h => least[n+h] < n+h)
    const v = n+H[i], a = least[v], b = v/a
    assert(least[b] === b && a <= Math.sqrt(Y) && a > z)
    const bucket = keyed[i].get(a) || new Set()
    assert(!bucket.has(b))
    bucket.add(b)
    keyed[i].set(a,bucket)
  }
  const slip = keyed.flatMap(m => [...m.values()]).reduce((s,b) => s+b.size,0)
  assert.equal(A+slip,R)
  maxSlip = Math.max(maxSlip,slip)
  cases++
}
assert.deepEqual({cases,sites,maxSlip}, {cases:80,sites:2600000,maxSlip:1217})
console.log({cases,sites,maxSlip})
