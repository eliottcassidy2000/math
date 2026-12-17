# A square source at landing 12 is excluded through 78 on the four sharp 12/13 cylinders

Take the four exact (12/13) simultaneous ordinary-join cylinders of the [sharp 75-step census](https://github.com/eliottcassidy2000/math/blob/cb75fd6129125fd9418103850b068fa55dcddf28/research/collatz-landing13-first-genuine-double-square-shared-joins-71-75.md), imposing both square chords and the forced low 17 bits from the [one-triple corridor](https://github.com/eliottcassidy2000/math/blob/840841155de7e0355bb16ecfcd51c1b27b73e3c4/research/collatz-landing12-13-one-triple-sharp-and-dyadic-register.md). **No smaller fresh square source can enter landing 12 within 78 reverse moves on any of these four cylinders.** Ordinary joins at length 75 are unaffected. This is not a census of all stretches of the 12/13 Pell ray; the four named ternary classes are fixed.

## The low bits matter for the seed address, not the final parity of a named word

If the common forward prefix has length (t) and (a) odd moves, its landing is affine with slope (3^a/2^t). A fixed reverse word of length (L) with (b) odd inverses has slope (2^L/3^b) from that landing. Two seeds with the same forward prefix differ by a multiple of (2^t), so any two *integral* source endpoints for that word agree modulo (2^L). Thus a few more low seed bits cannot change the endpoint's mod-8 test at length 75; they should instead be built into the **shared input** for the higher-precision and odd-prime square tests. In fact both ordinary words on each of the four published cylinders have source (7\pmod8), except one landing-13 word (on ternary residue 1533077019260) with source (3\pmod8). None of those eight named sources is a square.

## Linked screen through 78

Write the seed as (1019+512\cdot3^{14}(12+16v)). Fix (v) modulo (3^{26}) in each listed cylinder, then merge (n\equiv89083\pmod{2^{17}}). Before asking for a square source, the length-75 joint result already excludes any smaller fresh source into 12 below length 75 on these cylinders: a length-70 source into 13 is present on each, so an earlier source into 12 would contradict the shared cutoff. Strip final paired halvings in inverse order from any even square source to get an odd one; the fresh incoming edge survives and the smaller source only decreases. As in the [OEO suffix audit](https://github.com/eliottcassidy2000/math/blob/43d6a780f8dc3e0e1bafc4da92cd0e8fcd390210/research/collatz-first-thirteen-square-source-through-53-local-global-length-52.md), a positive odd square endpoint must end in OEO in this search. We retain the exact inverse-integrality and predecessor rules and prune with the same favorable all-odd-inverse height estimate. A forward odd edge at landing 12 means a fresh reverse word must start E.

Zero formal OEO words survive for each of lengths 75, 76, 77; at 78 there is exactly one per cylinder. For the last four, first impose reverse integrality on the already marked seed cylinder. Then evaluate the *three* affine forms on its one remaining integer lift: chord 12, chord 13, and rival source. Their square residue sets have empty joint intersection at the following small moduli:

```
v mod 3^26       rejecting modulus for the three squares
1525968851543    881
2223648235511    97
486557943308     31²
1533077019260    17
```

No Pell-orbit classification is needed to exclude these four at length 78. The last candidate already fails mod 17; retaining higher powers on it is unnecessary. The result is a lower bound on a square source at landing 12 on these four cylinders, not an assertion that any length-79 candidate lifts globally or that there is no square source at other landings.

## Exact replay (JavaScript)

```js
const mod=(x,m)=>(x%m+m)%m;
function gcd0(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function inv(a,m){if(m===1n)return 0n;let b=m,u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("unit");return mod(u,m);}
function impose(a,b,m){
 let g=gcd0(a,m);if(b%g)return null;m/=g;return [mod(b/g*inv(mod(a/g,m),m),m),m];
}

const v=[1525968851543n,2223648235511n,486557943308n,1533077019260n],Q=Array.from({length:100},(_,i)=>2n**BigInt(i)),P=Q.map((_,i)=>3n**BigInt(i));
const gcd=gcd0;
const min=27584393904123n,G=2n**17n*3n**40n;
const seed=v=>{let n=1019n+512n*3n**14n*(12n+16n*v),S=8192n*3n**40n;
for(let i=0;i<16;i++,n+=S)if(n%131072n===89083n)return n;throw Error('seed');};
function run(n,L){
 let a=1n,b=1n,c=0n;const w="110110110101";
 for(let t of w){if(t==="1"){a*=3n;c=3n*c+b;}b*=2n;}
 let visits=0,hits=[];
 const R=L-3;
 function go(k,h,C,s){
  visits++;
  const A=a*Q[k],D=b*P[h], t=R-k;
  if((A*n+C)%gcd(A*G,D)!==0n)return;
  const Z=D*P[t],d=8n*A*Q[t]-9n*Z,v=8n*(C+D)*Q[t]-15n*Z;
  if(d>=0n&&d*min+v>=0n)return;
  if(k===R){const CC=8n*C-7n*D, DD=9n*D, AA=8n*A;
    if((AA*n+CC)%gcd(AA*G,DD)===0n)hits.push([s+"OEO",h+2,AA.toString(),CC.toString(),DD.toString()]);
    return;
  }
  go(k+1,h,2n*C,s+"E"); // forward incoming at step 12 odd, so reverse E first
  if(k)go(k+1,h+1,2n*C-D,s+"O");
 }
 go(0,0,c,"");
 return {n:n.toString(),L,visits,hits};
}

const got=[881,97,961,17];
function chord(w){let [a,b,c]=[1n,1n,0n];for(let s of w){if(s==="1"){a*=3n;c=3n*c+b;}b*=2n;}return [a+b,b,c];}
const W="1101101101011", A=chord(W.slice(0,12)),B=chord(W);
function check(root,word,m){
 const [s,h,X,Y,Z]=word,[a,b,c]=[X,Z,Y].map(BigInt);
 const [t,M]=impose(a*G,-a*root-c,b),n=root+G*t,d=G*M;
 let stages=[A,B,[a,b,c]].map(([i,j,k])=>{if((i*n+k)%j||i*d%j)throw Error("division");return [(i*n+k)/j,i*d/j];});
 const R=new Uint8Array(m);for(let i=0;i<m;i++)R[i*i%m]=1;
 const D=stages.map(t=>t.map(x=>Number(mod(x,BigInt(m)))));
 for(let j=0;j<m;j++)if(D.every(([a,b])=>R[(a+b*j)%m]))throw Error("local survives");
}
for(let i=0;i<v.length;i++){
 const n=seed(v[i]);if(n%131072n!==89083n)throw Error("dyadic");
 for(let L=75;L<78;L++)if(run(n,L).hits.length)throw Error("too early");
 const r=run(n,78);if(r.hits.length!==1)throw Error("census");
 check(n,r.hits[0],got[i]);
}
```
