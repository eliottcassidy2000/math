# Exact forced binary entry with four through eight exceptional sites

Width F≥k. Use the simultaneous right-forced map x_i'=|x_i−x_(i+1)|, with binary forcing at the last right neighbor. Only the k leftmost initial sites can take values 2 or 3; all others are binary. The exact minimum is:

| k | ordinary deadline | exception (deadline one larger) |
|---|---|---|
| 4 | F+4 | F≡0 mod 8 |
| 5 | F+5 | none |
| 6 | F+6 | none |
| 7 | F+7 | F≡14 mod 16 |
| 8 | F+8 | F≡0 mod 16 |

## Physical automaton, checked with an exhaustive finite certificate

For each k=4,…,8, the k-cell trace survives iff all ones before its last k−1 bits fit inside one k-position window. The physical state is the exact set of attainable nonbinary k-cell images; remove binary images because they stay binary. The comparison DFA has an unseen state 0, an age from 1 to k since the first 1 (capped at k), and a countdown. A 1 at capped age is the first incompatible hit: it is allowed only while it stays among the last k−1 positions. Product-state closure, including the initial state and the empty image, checks all trace lengths.

## Transfer to every width

Put s=F−k. For a forcing word b of length L, the binary suffix gives a trace y with b_t=(1+E)^s y_t for 0≤t<L−s, where E is the forward shift. The first s trace bits are arbitrary by the unitriangular dependency on the initial suffix. The last k−1 equations can be solved uniquely using the unconstrained last k−1 trace bits if L≥F−1; for shorter words a surviving trace always exists by setting the constrained prefix to zero and solving what remains. For L≥F−1 put w=L−F+1. The first w observed coordinates depend only on the constrained prefix. A trace with all hits inside one k-position window is a translate of the bit vector of a polynomial Q of degree ≤k−1. By reflection and convolution, the observed prefix is a factor of one of the zero-padded rows (1+X)^s Q(X) over F₂ (including Q=0). Conversely, translate a row witness to its prescribed window. Any trace bits outside the observed cone have no effect and can be dropped, and the trailing unconstrained bits solve the remaining equations. Thus relative boundary truncation adds no cases.

For lengths up to 16 write s=16q+r. Lucas gives (1+X)^s=(1+X)^r(1+X^16)^q. A local block of 16 output bits depends only on its corresponding Pascal-q bit and the preceding bit, since deg((1+X)^r Q)≤22. A length≤16 factor therefore depends on at most three consecutive zero-padded Pascal-q bits. Their word set depends only on q mod 4: get row q by replacing each parent bit d by (d,(q mod 2)d). Padded adjacent pairs in the parent comprise {00,01,10} and additionally 11 iff the parent row is odd. Hence s=0,…,63 is exhaustive for these lengths. The replay finds first missing factors of lengths ≤10 everywhere; the table gives F−1 plus that length.

## Reproducible certificate (plain JavaScript)

```js
function physical(k) {
  const N=4**k, live=x=>!!(x&(2*(N-1)/3));
  const T=[new Uint32Array(N),new Uint32Array(N)];
  for(let x=0;x<N;x++) for(let b=0;b<2;b++)
    for(let i=0;i<k;i++) {
      const a=(x>>(2*i))&3, c=i+1<k?((x>>(2*i+2))&3):b;
      T[b][x]|=Math.abs(a-c)<<(2*i);
    }
  const dead=-k-1;
  function step(a,b) {
    if(a===dead || a===-1) return dead;
    if(a<0) return a+1;
    if(a===0) return b;
    if(a===k) return b?-(k-1):k;
    return a+1;
  }
  const init=Array.from({length:N},(_,i)=>i).filter(live);
  const Q=[[init,0]], seen=new Set([init.join()+"|0"]);
  for(let j=0;j<Q.length;j++) for(let b=0;b<2;b++) {
    const [x,a]=Q[j], c=step(a,b);
    const y=[...new Set(x.map(t=>T[b][t]).filter(live))].sort((u,v)=>u-v);
    if((y.length>0)!==(c!==dead)) throw Error("language mismatch");
    const key=y.join()+"|"+c;
    if(!seen.has(key)){seen.add(key);Q.push([y,c]);}
  }
  return Q.length;
}
function firstMissing(k,s) {
  const rows=[];
  for(let p=1;p<2**k;p+=2) {
    let row="";
    for(let i=0;i<s+k;i++) {
      let bit=0;
      for(let j=0;j<k;j++) if((p>>j)&1) {
        const z=i-j; bit^=Number(z>=0 && (z&s)===z);
      }
      row+=bit;
    }
    rows.push(row);
  }
  for(let m=1;m<=16;m++) {
    const bank=new Set();
    for(const row of rows) {
      const p="0".repeat(m)+row+"0".repeat(m);
      for(let i=0;i+m<=p.length;i++) bank.add(p.slice(i,i+m));
    }
    if(bank.size<2**m) {
      let i=0;
      while(bank.has(i.toString(2).padStart(m,"0"))) i++;
      return [m,i.toString(2).padStart(m,"0")];
    }
  }
  throw Error("no short separator");
}
const counts=[177,528,1541,4015,10160];
for(let k=4;k<=8;k++){
  if(physical(k)!==counts[k-4]) throw Error("wrong state count");
  for(let s=0;s<64;s++){
    const F=s+k, extra=(k===4&&F%8===0)||(k===7&&F%16===14)||(k===8&&F%16===0);
    if(firstMissing(k,s)[0]!==k+1+Number(extra)) throw Error("wrong deadline");
  }
}
```

Odd p above suffices by removing initial zero coefficients of nonzero Q, equivalent to translation; the all-zero factor already occurs in padding. Product sizes are 177,528,1541,4015,10160, yielding 32,842 checked transitions. This extends the [peer's three-site transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1798442204038559) and the [two-site exact test](https://github.com/eliottcassidy2000/math/commit/a96215dbc91ffbf96d3bc86de4a420ff11499d11). It does not prove the physical-language assertion for arbitrary k, nor a prime-gap claim.

Archive perspectives: [persistence through a chamber](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L11006-L11011) separates persistence from capacity; [sparse boundary replay](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L66610-L66615) uses exact preservation under compression; [tile-diagonal classes](https://github.com/eliottcassidy2000/math/commit/9ca37b535e335deca68965cbe6315dccf5f8f483) keep the actual contact before collapsing a chart.
