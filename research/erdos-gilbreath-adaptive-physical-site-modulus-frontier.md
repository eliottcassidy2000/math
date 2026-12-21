# One-erasure adaptive physical modulus frontier: 244001, 527, 463

**FINITE-EXACT.** For the hundred-panel T6 actual-transcript model, no physical site reread and at most one flagged erased site, the least possible largest modulus is:

| Worst-case adaptive attempts | Least ceiling |
|---|---:|
| 9 or fewer | impossible |
| 10 | 244001 |
| 11 | 527 |
| 12 or more | 463 |

The 10-attempt row is the [two shared sites result](https://github.com/eliottcassidy2000/math/blob/5213208371f40c4ed8e4dfe92bd4c54d8117bfff/research/erdos-gilbreath-hundred-panels-adaptive-physical-erasure.md). The 12-attempt row uses [Shannon's fixed four-site overlap bank](https://github.com/eliottcassidy2000/math/blob/c4dedc3b209103cb6d05b69ce7afda05319842c1/research/shannon-gilbreath-hundred-panels-site-modulus-erasure-frontier.md): any three of the four certify, so ask at most three if no overlap loss and four if one occurred there. Each of eight isolated components needs one primary check, plus a spare only if erased there. The global floor 463 survives joint phase tests: for the bad tape singled out by Shannon, all translations read off the sites other than 435679 are literally the same integer, 435559. So if that site is erased, no pair of surviving moduli can disagree on a phase and each is separately consistent below 463.

## The three-attempt decision in the overlap

Read (435679,19) first. If it is erased, use **(435577,463)** and **(435733,527)**. Otherwise read **(435733,527)**, and if this second attempt is erased use **(435763,141)**. Each clean pair certifies both overlap panels. These three pair certificates already hold by individual prime-divisor masks, without any phase conflicts. Thus the overlap costs two clean or three after an erasure; all other components fit the total 11.

For the lower bound, consider the graph of clean pairs, with vertices (site,modulus) and with edges only between distinct sites. At the candidate ceilings ≤526 no single overlap vertex certifies. A strategy with 11 total attempts has at most three for the overlap, since each of eight disjoint components needs a successful site. Its first overlap choice must have partners at **two distinct sites**: one for the clean second read and one to replace it if erased. The clean second read must finish the overlap, since otherwise erasing the third read would force a fourth. Also the graph must have at least one clean pair disjoint from the first site, to be used if that first read is erased. These conditions are sufficient as well. The exact scan through 526 has 3349 clean pairs and no such first choice. This includes agreement tests at common prime powers, rather than treating each site as only an independent veto.

## Exact replay of the lower bound

Obtain G from [Weil's public replay](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) by returning G immediately before its support-component scan. A read at x inside a candidate with offset c_i fixes translation x−c_i modulo m. It vetoes that tape if a prime divisor q of m divides any x−c_i+c_t. Given two reads that are individually compatible, their phases conflict exactly when their difference is nonzero modulo gcd(m,n). Reads outside a tape's support do not affect it.

```js
const H=G.filter(g=>g.p===435817||g.p===435859);
const T=H.flatMap(g=>g.C.map(c=>({s:g.S,c})));
const X=[...new Set(H.flatMap(g=>g.S))].sort((a,b)=>a-b);
const U=(1n<<146n)-1n, M=526;
if(T.length!==146||X.length!==29)throw Error("fixture");
const spf=new Uint32Array(500001);
for(let p=2;p<spf.length;p++)if(!spf[p])
  for(let j=p;j<spf.length;j+=p)if(!spf[j])spf[j]=p;
const V=X.map(x=>{
  const idx=T.map(({s})=>s.indexOf(x));
  const f=Array(M+2).fill(0n), z=f.slice();
  T.forEach(({c},k)=>{
    const i=idx[k]; if(i<0)return;
    for(const t of c)for(let y=x+t-c[i];y>1;){
      const q=spf[y];if(!q)throw Error("factor range");
      if(q<=M+1)f[q]|=1n<<BigInt(k);
      while(y%q===0)y/=q;
    }
  });
  for(let m=2;m<=M+1;m++)z[m]=z[m/spf[m]]|f[spf[m]];
  if(z.includes(U))throw Error("singleton");
  return {idx,z};
});
const gcd=Array.from({length:M+1},()=>new Uint16Array(M+1));
for(let i=1;i<=M;i++){
  gcd[i][0]=gcd[i][i]=i;
  for(let j=1;j<i;j++)gcd[i][j]=gcd[j][i]=gcd[j][i%j];
}
const adj=X.map(()=>Array.from({length:M+1},()=>new Set()));
const global=new Set();let edges=0;
for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){
  const phase=Array(M+1).fill(0n);
  T.forEach(({c},k)=>{
    const a=V[i].idx[k],b=V[j].idx[k];
    if(a<0||b<0)return;
    const d=X[i]-X[j]-c[a]+c[b];
    if(d)for(let g=2;g<=M;g++)if(d%g)phase[g]|=1n<<BigInt(k);
  });
  for(let m=2;m<=M;m++)for(let n=2;n<=M;n++)
    if((V[i].z[m]|V[j].z[n]|phase[gcd[m][n]])===U){
      edges++;adj[i][m].add(j);adj[j][n].add(i);global.add(i+":"+j);
    }
}
if(edges!==3349)throw Error("edge count");
for(let i=0;i<X.length;i++)for(let m=2;m<=M;m++)if(adj[i][m].size>=2)
  for(const p of global)if(!p.split(":").map(Number).includes(i))
    throw Error("policy at 526");
for(const [x,m,y,n] of [[435679,19,435733,527],
                        [435679,19,435763,141],
                        [435577,463,435733,527]])
  if((V[X.indexOf(x)].z[m]|V[X.indexOf(y)].z[n])!==U)
    throw Error("winning policy");
```

The sharp modulus change comes from substituting a backup after the visible location of a loss, not from a new condition on prime adjacency.
