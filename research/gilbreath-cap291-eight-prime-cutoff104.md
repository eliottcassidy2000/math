# Exact cap-291 high-plateau cutoff through prime 23

At half-gap cap H≤291, with first-difference heights alternating between a and b and b−a≥H/2, the maximum wheel-admissible length through odd prime 23 is **104 half-gaps**. This tightens the [108 through prime 19](https://github.com/eliottcassidy2000/math/blob/a96f93da67c17dcaacdae35f451b4e33d0c2c00a/research/gilbreath-cap291-exact-six-and-seven-prime-cutoffs.md). The 104 witness has (a,b)=(15,159), actual cap 282, span 31800. The old height pair (15,162) drops to 89. The particular 104 witness fails at 29, so it does not certify prime realizability.

## The two masks must follow the same word

The previous proof dispatches 3∤a below 100 and normalizes the other case by dividing all half-gaps and both heights by 3. Retain both partial ends when folding into pairs. Before adding the two new masks, test at target 104: the 5–11 wheel leaves 29 normalized parameters, and the 5–17 wheel leaves exactly (a,c,H)=(5,48,96),(5,49,97), where c=b−a. Thus no other parameter can beat a 104 witness. For each surviving pair, use the old 17-wheel acyclic recursion as an upper bound on every suffix. Carry a 19-bit mask and a 23-bit mask down the **same** suffix, deleting the forbidden start at each visited offset in both. At a first partial end also delete the forbidden starts at the first two endpoints. An accepted word has individually nonempty masks, so its phases combine with the old start by CRT. It is not enough to optimize separately on the two lifts because their feasible words can differ.

## Replay

Use `solve` from the linked cap-291 note, then run the following new two-mask lift and full parameter screen. No external libraries or floating point are needed.

```js
const with23 = function solve(c,a,H,ps,cap=10000){
 const b=a+c,L=H-b,W=ps.reduce((n,p)=>n*p,1);
 const ok=new Uint8Array(W),U=[];for(let P=1;P<W;P++)if(ps.every(p=>P%p)){ok[P]=1;U.push(P);}
 const M=new Uint16Array(2*(L+1)*W),trace=new Uint8Array(M.length);
 function rec(e,x,P){const id=(e*(L+1)+x)*W+P,v=M[id];if(v===65535)throw Error("cycle");if(v)return v-1;M[id]=65535;
 const I=(P+2*(x+b*e))%W;if(!ok[I]){M[id]=1;return 0;}
 const Q=(P+4*x+2*b)%W;if(!ok[Q]){M[id]=2;return 1;}
 let n=2,t=0;
 if(x+a<=L){const z=2+rec(1-e,x+a,Q);if(z>n){n=z;t=1}}
 if(a&&x>a){const z=2+rec(1-e,x-a,Q);if(z>n){n=z;t=2}}
 M[id]=n+1;trace[id]=t;return n;}

const p=19,mask=(1<<p)-1, mask23=(1<<23)-1;
function fit(N){
 let tries=0;const miss=(m,O)=>m&~(1<<((p-(O%p))%p));
 function walk(e,x,P,j,m,O,bm){
  if(rec(e,x,P)<j)return null;tries++;
  const I=(P+2*(x+b*e))%W,Q=(P+4*x+2*b)%W;
  m=miss(m,O+2*(x+b*e));bm&=~(1<<((23-((O+2*(x+b*e))%23))%23));if(!m||!bm||!ok[I])return null;
  if(j===1)return[x+b*e];
  const R=O+4*x+2*b;m=miss(m,R);bm&=~(1<<((23-R%23)%23));if(!m||!bm||!ok[Q])return null;
  if(j===2)return[x+b*e,x+b*(1-e)];
  for(const y of new Set([x+a,x-a]))if(y>=1&&y<=L){const r=walk(1-e,y,Q,j-2,m,R,bm);if(r)return [x+b*e,x+b*(1-e),...r];}return null;
 }
 for(const e of [0,1])for(let x=1;x<=L;x++)for(const P of U){if(rec(e,x,P)>=N){const z=walk(e,x,P,N,mask-1,0,mask23-1);if(z)return{N,tries,g:z,P,e,x};}
  if(rec(e,x,P)<N-1)continue;
  for(const y of new Set([x+a,x-a]))if(y>=1&&y<=L){const prior=y+b*e,A=(P+W-2*prior)%W;if(ok[A]){const z=walk(e,x,P,N-1,miss(mask-1,2*prior),2*prior,(mask23-1)&~(1<<((23-(2*prior)%23)%23)));if(z)return{N,tries,g:[prior,...z],P,e,x,y};}}
 }return{N,tries};
}
let lo=0,hi=135,ans=null,tests=[];
while(lo<hi){const N=(lo+hi+1)>>1,z=fit(N);tests.push([N,z.tries,!!z.g]);if(z.g){lo=N;ans=z;}else hi=N-1;}
return {ans,tests};
};

const P=[5,7,11,13,17],out=[];let n=0;
for(let c=1;c<97;c++)for(let a=0;2*a<c;a++){let H=Math.min(97,2*c);if(a+c>=H||(a>0&&H-a-c<=a))continue;
if(solve(c,a,H,P.slice(0,3),104).best<104)continue; n++;
if(solve(c,a,H,P.slice(0,4),104).best<104)continue; if(solve(c,a,H,P,104).best<104)continue;out.push([c,a,H]);
}if(n!==29 || JSON.stringify(out)!=='[[48,5,96],[49,5,97]]')throw Error('candidate bank');
const results=out.map(([c,a,H])=>with23(c,a,H,P).ans.N);
if(results.join()!=='104,89')throw Error('cutoff');
console.log(results);
```

A compact independent witness check, in unnormalized half-gaps:

```js
const g=[93,78,237,222,63,78,237,252,93,78,237,252,93,108,267,252,93,78,237,252,93,108,267,282,123,108,267,252,93,78,237,252,93,78,237,222,63,78,237,252,93,78,237,252,93,108,267,252,93,78,237,222,63,78,237,252,93,78,237,222,63,48,207,192,33,18,177,162,3,18,177,192,33,18,177,192,33,48,207,192,33,48,207,192,33,48,207,222,63,78,237,252,93,108,267,252,93,108,267,252,93,78,237,252];
const O=[0]; for(const x of g) O.push(O.at(-1)+2*x);
if(g.length!==104 || Math.max(...g)!==282 || O.at(-1)!==31800 ||
 g.slice(1).some((x,i)=>Math.abs(x-g[i])!==[15,159][i%2]))throw Error('shape');
const rs=[2,3,5,7,11,13,17,19,23,29].map(p=>new Set(O.map(x=>x%p)).size);
if(rs.join()!=='1,1,3,6,10,12,16,18,22,29')throw Error('wheel');
```

The two masks are two exact CRT registers on a shared route, analogous to keeping the marked partner when folding a tournament. This tightens the finite wheel cutoff for this plateau family, not the Gilbreath boundary at prime 2.
