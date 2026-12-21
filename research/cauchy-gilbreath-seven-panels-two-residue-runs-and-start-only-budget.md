# A single residue-change run never spoils the seven Gilbreath apices

For the seven actual-prime fixtures in [Euclid's direct raw-band certificate](https://github.com/eliottcassidy2000/math/blob/7f72c7f75942c4daeaec77a77ff9ba319d38cca2/research/euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md), compare a candidate's nonzero mod-3 residue sequence to the actual one. Its disagreement support is a set of positions on the panel. **No candidate with a single interval of disagreement changes the apex**, even if *no* residues, including the first one, are supplied. Two disjoint runs do change it on the panels ending at 8,933, 1,552,079 and 1,552,121. The other four have no wrong apex with at most two runs; the replay also found none for those four with at most four runs.

There is a separate sharp result if the seven actual panel starts (not all 76 cone starts) are already supplied and the wheel is mod 3 only: **exactly two further reads** suffice. Use the indexed positions labeled by primes 8,887 and 1,551,853. The exact cost by disjoint prime neighborhood is one, zero, one. In the middle neighborhood, none of the former layer-start readings beyond the three whole-panel starts is needed. This is an optimum for the stated *planted*, anchored model. It is not a claim of unrestricted optimality when even the starts are optional. [Littlewood's seven-total bank](https://github.com/eliottcassidy2000/math/blob/2b46386ddb91587f493b1085e076cae1b1083e95/research/littlewood-gilbreath-seven-panels-seven-mod3-marks-no-free-start.md) is already a better bound on the distinct unanchored model. [Hardy's mod-15 replay](https://github.com/eliottcassidy2000/math/blob/7de67e42977186e23f74d4f041a641b3e840b4f9/research/hardy-gilbreath-seven-panels-zero-residue-reads-mod15-wheel.md) needs no supplied residue value with its stronger wheel.

## Exact reduction and comparison

Each half-gap has precisely two allowed values, differing by 2. Hence once past and next residues are specified, the half-gap is either uniquely determined or impossible. For a one- or two-run test, flip the residues 1↔2 precisely on the selected intervals, reconstruct those half-gaps, reject if any transition is impossible, then apply the exact integer absolute-difference fold. No candidate exact prime sizes enter this test. The low neighborhood has a two-run wrong-apex support {8839, 8849, 8861, 8887, 8893, 8923}; the last two panels reproduce the four minimal disagreement supports from [Lagrange's more strongly anchored model](https://github.com/eliottcassidy2000/math/blob/fb432b983cb2ffa3d7d1d844d651a5845578d08f/research/lagrange-gilbreath-seven-panels-one-extra-residue.md) already among their two-run rivals.

For the anchored budget, fixing a mark rules out exactly rivals that disagree there. The separate replay grows a set of witness constraints: test a hitting set on the current witness list; if it admits a hot completion, append that completion's disagreement support. A fixed lower bound of two can also be read directly from the existence of a hot completion in each of the first and last neighborhoods without optional marks, with disjoint available positions. Exhaustive independent verification of the two optional marks uses no residue except the seven supplied starts and those two marks. The leading prime-2 conjecture remains open.

## Replay of all one- and two-run cases
```js
const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const cap=[1446719,1551731,1551853,1551733,8887,1446689,1551961],N=1552121,C=new Uint8Array(N+1),P=[];
for(let i=2;i*i<=N;i++)if(!C[i])for(let j=i*i;j<=N;j+=i)C[j]=1;
for(let i=3;i<=N;i+=2)if(!C[i])P.push(i);
const starts=new Set(specs.flatMap(([d,p])=>{let e=P.indexOf(p);return P.slice(e-d-22,e-d);}));
const groups=specs.map(([d,p])=>{let e=P.indexOf(p);return P.slice(e-d-22,e+1);});

const all=[];
for(const S of groups){let n=S.length-1,r=S.map(p=>p%3),band=S.slice(1).map((p,i)=>{let v=(p-S[i])/2;return v-2*(Math.floor((v-1)/2)%2)}),trans=band.map(b=>[b,b+2]),v=new Int16Array(n),E=[];
 function test(runs){
  for(let i=0;i<n;i++){let d=(r[i+1]-r[i]+3)%3, b=trans[i];if(2*b[0]%3===d)v[i]=b[0];else if(2*b[1]%3===d)v[i]=b[1];else return;}
  for(let i=n-1;i>0;i--)for(let j=0;j<i;j++)v[j]=Math.abs(v[j]-v[j+1]);if(v[0]>=2)E.push(runs.flatMap(([a,b])=>S.slice(a,b+1)));
 }
 function go(k,off,runs){if(!k){test(runs);return;}for(let a=off;a<S.length;a++){for(let b=a;b<S.length;b++){r[b]=3-r[b];go(k-1,b+2,[...runs,[a,b]]);}for(let b=a;b<S.length;b++)r[b]=3-r[b];}}
 for(let k=1;k<=2;k++)go(k,0,[]);
 let f=[];for(let x of E.sort((a,b)=>a.length-b.length))if(!f.some(y=>y.every(j=>x.includes(j))))f.push(x);
 console.log([S.at(-1),E.length,f.length,f.slice(0,4)]);all.push(f);
}

```

## Replay of the exact anchored budget
(The zone search uses earlier feasible banks only as upper bounds. It tries smaller hitting sets and checks the resulting banks without supplying any of those earlier reads.)
```js
const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const cap=[1446719,1551731,1551853,1551733,8887,1446689,1551961],N=1552121,C=new Uint8Array(N+1),P=[];
for(let i=2;i*i<=N;i++)if(!C[i])for(let j=i*i;j<=N;j+=i)C[j]=1;
for(let i=3;i<=N;i+=2)if(!C[i])P.push(i);
const starts=new Set(specs.flatMap(([d,p])=>{let e=P.indexOf(p);return P.slice(e-d-22,e-d);}));
const groups=specs.map(([d,p])=>{let e=P.indexOf(p);return P.slice(e-d-22,e+1);});

const base=new Set(groups.map(g=>g[0])),zones=[[0,2],[2,5],[5,7]],seed=[8887,1446617,1446437,1446239,1551853,1551733,1551731,1551647,1551289];
function fail(Ss,bank){for(const S of Ss){let n=S.length-1,b=S.slice(1).map((p,i)=>{let v=(p-S[i])/2;return v-2*(Math.floor((v-1)/2)%2)}),w=new Int16Array(n),T=Array.from({length:n},()=>new Int16Array(n)),rs=new Uint8Array(n),g=S.slice(1).map(p=>base.has(p)||bank.includes(p)?p%3:0);
 function f(i,r){if(i===n)return T[n-1][n-1]>=2;
 const z=T[i],p=T[i-1];for(let k=0;k<2;k++){const x=b[i]+2*k,s=(r+2*x)%3;if(!s||g[i]&&g[i]!==s)continue;
 w[i]=x;rs[i]=s;z[0]=x;for(let j=1;j<=i;j++)z[j]=Math.abs(z[j-1]-p[j-1]);if(f(i+1,s))return true;}return false;}
 if(f(0,S[0]%3))return {p:S.at(-1),e:S.slice(1).filter((p,i)=>p%3!==rs[i]),t:[...w]};}return null;}
const result=[];
for(const [l,h] of zones){const Ss=groups.slice(l,h),sites=[...new Set(Ss.flat())], upper=seed.filter(x=>sites.includes(x));let E=[],hits=0;
 function hitset(k){function go(s,Q){if(!Q.length)return s;if(s.length===k)return null;const A=Q.reduce((a,b)=>a.length<=b.length?a:b);for(const x of A){const c=go([...s,x],Q.filter(e=>!e.includes(x)));if(c)return c;}return null;}return go([],E.map(f=>f.e));}
 let winner=upper;
 for(let k=0;k<upper.length;k++){
  for(;;){const H=hitset(k);if(!H)break;const f=fail(Ss,H);hits++;if(!f){winner=H;break;}E.push(f);}
  if(winner!==upper)break;
 }
 if(fail(Ss,winner))throw Error('bad upper');
 result.push({winner,E,hits});console.log([winner,E.length,hits]);
}

```
