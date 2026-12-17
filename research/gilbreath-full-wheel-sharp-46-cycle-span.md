# The sharp 46-edge full-wheel rainbow guard span is 1259

The [balanced-palette bound through 64](https://github.com/eliottcassidy2000/math/blob/c7bc72a24448bb3a486fd9500a8086de7cad39bc/research/hardy-gilbreath-rainbow-guard-thirty-and-palettes-through64.md) is attained at length 46. This extends the [full-wheel witnesses through 42](https://github.com/eliottcassidy2000/math/blob/701aeb1ab326201adc0d2739b3afea64a09660eb/research/heraclitus-gilbreath-full-wheel-rainbow-cycles-through-42.md), without making a claim at length 44. The result concerns selected modular sites, not consecutive primes or a fold tape.

Every edge is longer than half the span, so it crosses between the two midpoint shores. All edge lengths are odd primes greater than 3 (46 distinct primes alone force the span to be greater than 6). Wheel admissibility mod 3 gives two usable residues; each edge changes residue, so each alternating shore has fixed mod-3 residue. Each shore likewise has fixed parity. The positive lengths therefore all belong to the same mod-6 class r. Equal sums on the two alternating halves imply that the total is 46r mod 12. If H is the largest label used, all labels are still in (H/2,H], regardless of any spare geometric width. For prime H<1259 only 1229 and 1231 have enough primes in either class. In both cases the same 46 labels are forced, all 5 mod 6, but their sum is 42584≡8 (mod 12), not 46·5≡2. So both fail before geometry.

The construction treats a low site as 6u and a high site as H−6v, so each prime length colors a diagonal u+v=(H−length)/6 in a bipartite matrix. Select each color once, requiring all selected shore sites to have degree two. The search chooses the most constrained unused color or unfinished vertex, tracks the actual endpoints of the open paths, and only closes a path if it is the sole remaining component on the final move. Small wheel conditions prune the search; a separate full-wheel replay below certifies the result.

```js
const w=[0,1259,42,1025,6,1187,84,1181,480,1121,474,1151,180,899,90,1019,162,1139,276,935,54,1007,210,1049,222,1109,60,1247,24,1175,12,1205,384,1067,126,869,216,977,204,1217,186,1097,150,1211,120,1229];
const H=1259,n=46;
const prime=q=>{if(q<2)return false;for(let d=2;d*d<=q;d++)if(q%d===0)return false;return true;};
const P=Array.from({length:H+1},(_,x)=>x).filter(prime),blocked=[];
for(const h of P) if(h<H) for(const r of [1,5]){
  const T=P.filter(q=>q<=h&&2*q>h&&q%6===r);
  if(T.length<n)continue;
  if(T.length!==n || (T.reduce((s,q)=>s+q,0)-n*r)%12===0)throw Error("lower bound");
  blocked.push(h);
}
if(String(blocked)!=="1229,1231")throw Error("candidate census");
const lengths=w.map((x,i)=>Math.abs(x-w[(i+1)%w.length]));
if (w.length!==n||new Set(w).size!==n||Math.min(...w)!==0||Math.max(...w)!==H||
    new Set(lengths).size!==n||lengths.some(q=>!prime(q)||2*q<=H)||
    P.some(q=>q>2&&q<=n&&new Set(w.map(x=>x%q)).size===q)) throw Error("witness");
```

At small wheels one may for example leave residues 1,3,2,3,10 free at primes 3,5,7,11,13 respectively. At 43 the displayed placement still keeps at least residue 2 free.
