# Exact high-plateau wheel ceilings at and below cap 291

Extend the [first five-prime repeat](https://github.com/eliottcassidy2000/math/blob/ac6cc48afc0df4e2bebbe3bb059d5ebb5b9b2370/research/gilbreath-high-plateau-five-prime-first-repeat-cap291.md) from the named repeated word to **all high positive or zero alternating height pairs**. For half-gap cap H≤291, and alternating absolute differences a,b=a+c with c≥H/2, the longest word whose consecutive endpoint offsets avoid some residue class independently at each wheel prime is:

- **135 half-gaps** for primes 3,5,7,11,13,17, attained at (a,b)=(15,162).
- **108 half-gaps** after adding 19, attained at (a,b)=(15,159). For the old named pair (15,162), the new ceiling is **92**.

The six maximal words of length 135 at the first wheel (three reversal pairs) all cover every residue mod 19; they span 44,568 in prime units. The longest word in the second wheel need not lie in the former repeat's height pair. The particular 108 witness below is killed by 23 and 37. These are wheel cutoffs, not actual-prime realizations or a result on the Gilbreath wall.

## Preserve endpoints at both sides of a folded strip

Use low gap x and phase e. One complete pair uses (x+eb,x+(1-e)b), starts at P and visits I=P+2(x+eb), Q=P+4x+2b. The new state is (1-e,x±a,Q). The sign of the b-step alternates because c≥H/2 and a≥0. A first or last half-pair is accounted for: before the first complete pair, a possible gap is y+eb with y=x±a; at the right, add just the first gap of a pair if I survives and Q fails. The dynamic-programming score measures original gaps, not pairs. In the first five-prime calculation only the (15,162) pair can repeat, but the optimization for finite word length must still scan all height pairs.

If 3 divides a, two adjacent complete pairs require b≡x≡0 mod 3 (the [mod-three signed table](https://github.com/eliottcassidy2000/math/blob/deb789cfade6e709f21ba9678205ebf66a626905/research/gilbreath-high-positive-plateau-mod3-two-rails.md) with unchanged low residue). Since every gap then is divisible by 3, pass to normalized half-gaps and heights and divide the marked residue by 3 modulo the other primes. The omitted prime 3 can independently take any nonzero starting phase. This reduces the bounds to H'≤97. For each normalized c it suffices to use H'=min(97,2c); increasing H' only adds states. If 3 does not divide a, there are at most two period-four rails and a bounded connector. On each rail its advance S≤8·291 is a multiple of 4. At least one of 3,5,7,11 does not divide S (their product times 4 is 4,620), so no complete rail can contain eleven or more four-gap periods. Even allowing both partial periods and connector gaps gives fewer than 100 total gaps. All these arguments apply to the wheel-avoidance problem even if one does not choose an actual start.

## Pruning and results

For the 17 wheel at target 135, only normalized pairs (a,c)=(5,41),(5,48),(5,49) survive testing on 5,7,11,13. Their exact 17-wheel lengths are 91,117,135 respectively. For the 19 wheel at target 109, 1,200 normalized candidates reduce to 28 under 5·7·11, then 6 under 13 and 2 under 17. Those last two pairs have (a,c)=(5,48),(5,49); their exact 19-wheel lengths are 108 and 92. Thus no other pair can exceed 108, and a witness reaches it. To avoid building a huge 19-lift, the replay keeps the 17-wheel start fixed and transports a 19-bit mask of possible additional starting residues along **the same** path. Independence follows by CRT. Searching with a requested length truncated by the old DP is exact.

A 108-gap witness uses this initial residue R=372467 modulo 3·5·7·11·13·17·19. Its maximum half-gap is 282 and its span is 30060:
```
18 3 162 177 18 3 162 177 18 33 192 177 18 33 192 177 18 33 192 177 18 3 162 177 18 33 192 207 48 63 222 237 78 93 252 237 78 63 222 237 78 93 252 267 108 93 252 237 78 93 252 237 78 63 222 237 78 93 252 237 78 93 252 267 108 123 282 267 108 93 252 237 78 93 252 267 108 93 252 237 78 63 222 207 48 63 222 237 78 63 222 207 48 33 192 207 48 33 192 207 48 33 192 177 18 33 192 207
```

## Replay

The archival analogues are the [folded 28-cycle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-two-height-folded-wheel-first-28-cycle.md), which preserves which shore a small step occurred on; the [Pisano-style residue horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/mod15-height-cycle-finite-horizon-entropy.md), which retains the wrap at the cap; and the [triangular zero-grid tape](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/figurate-zero-grid-gilbreath-pulse.md), which retains unmatched endpoints under folding. None identifies raw wheel viability with actual primes.

```js
const solve = function solve(c,a,H,ps,cap=10000){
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
 let best=0,seed;
 try{for(let e=0;e<2;e++)for(let x=1;x<=L;x++)for(const P of U){
  const s=rec(e,x,P);
  const pre=[x+a,x-a].find(y=>y>=1&&y<=L&&ok[(P+W-2*(y+b*e))%W]);
  const k=s+(pre===undefined?0:1);if(k>best){best=k;seed=[e,x,P,pre];}
  if(best>=cap)return{best,seed};
 }}catch(e){if(e.message==="cycle")return{best:Infinity};throw e;}
 let [e,x,P,pre]=seed??[0,1,1,undefined],g=pre===undefined?[]:[pre+b*e];
 for(;g.length<best;){const t=trace[(e*(L+1)+x)*W+P];g.push(x+b*e);if(g.length===best)break;g.push(x+b*(1-e));if(!t)break;P=(P+4*x+2*b)%W;x+=t===1?a:-a;e=1-e;}
 return {best,seed,g};
};
const with19 = function solve(c,a,H,ps,cap=10000){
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

const p=19,mask=(1<<p)-1;
function fit(N){
 let tries=0;const miss=(m,O)=>m&~(1<<((p-(O%p))%p));
 function walk(e,x,P,j,m,O){
  if(rec(e,x,P)<j)return null;tries++;
  const I=(P+2*(x+b*e))%W,Q=(P+4*x+2*b)%W;
  m=miss(m,O+2*(x+b*e));if(!m||!ok[I])return null;
  if(j===1)return[x+b*e];
  const R=O+4*x+2*b;m=miss(m,R);if(!m||!ok[Q])return null;
  if(j===2)return[x+b*e,x+b*(1-e)];
  for(const y of new Set([x+a,x-a]))if(y>=1&&y<=L){const r=walk(1-e,y,Q,j-2,m,R);if(r)return [x+b*e,x+b*(1-e),...r];}return null;
 }
 for(const e of [0,1])for(let x=1;x<=L;x++)for(const P of U){if(rec(e,x,P)>=N){const z=walk(e,x,P,N,mask-1,0);if(z)return{N,tries,g:z,P,e,x};}
  if(rec(e,x,P)<N-1)continue;
  for(const y of new Set([x+a,x-a]))if(y>=1&&y<=L){const prior=y+b*e,A=(P+W-2*prior)%W;if(ok[A]){const z=walk(e,x,P,N-1,miss(mask-1,2*prior),2*prior);if(z)return{N,tries,g:[prior,...z],P,e,x,y};}}
 }return{N,tries};
}
let lo=0,hi=135,ans=null,tests=[];
while(lo<hi){const N=(lo+hi+1)>>1,z=fit(N);tests.push([N,z.tries,!!z.g]);if(z.g){lo=N;ans=z;}else hi=N-1;}
return {ans,tests};
};
const maximal17 = function solve(c,a,H,ps,cap=10000){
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
 let best=0,seed,seeds=[];
 try{for(let e=0;e<2;e++)for(let x=1;x<=L;x++)for(const P of U){
  const s=rec(e,x,P);
  const pre=[x+a,x-a].find(y=>y>=1&&y<=L&&ok[(P+W-2*(y+b*e))%W]);
  const k=s+(pre===undefined?0:1);if(k>best){best=k;seed=[e,x,P,pre];seeds=[];}if(k===best){if(s===best)seeds.push([e,x,P,undefined]);for(const y of new Set([x+a,x-a]))if(s+1===best&&y>=1&&y<=L&&ok[(P+W-2*(y+b*e))%W])seeds.push([e,x,P,y]);}
  if(best>=cap)return{best,seed};
 }}catch(e){if(e.message==="cycle")return{best:Infinity};throw e;}
 let [e,x,P,pre]=seed??[0,1,1,undefined],g=pre===undefined?[]:[pre+b*e];
 for(;g.length<best;){const t=trace[(e*(L+1)+x)*W+P];g.push(x+b*e);if(g.length===best)break;g.push(x+b*(1-e));if(!t)break;P=(P+4*x+2*b)%W;x+=t===1?a:-a;e=1-e;}
 const words=new Set;let count=0;function roll(e,x,P,arr){if(arr.length>=best){count++;words.add(arr.join(','));return;}const j=rec(e,x,P),Q=(P+4*x+2*b)%W;arr.push(x+b*e);if(arr.length>=best){roll(e,x,P,arr);arr.pop();return;}arr.push(x+b*(1-e));if(arr.length>=best){roll(e,x,P,arr);arr.pop();arr.pop();return;}for(const y of new Set([x+a,x-a]))if(y>=1&&y<=L&&2+rec(1-e,y,Q)===j)roll(1-e,y,Q,arr);arr.pop();arr.pop();}for(const [e,x,P,z] of seeds)roll(e,x,P,z===undefined?[]:[z+b*e]);return {best,seeds:seeds.length,count,words:[...words]};
};
const P=[5,7,11,13,17], tiers=[0,0,0,0], lift=[], three=[];
for(let c=1;c<97;c++)for(let a=0;2*a<c;a++){
 let H=Math.min(97,2*c);
 if(a+c>=H||(a>0&&H-a-c<=a))continue;
 tiers[0]++;
 const old=solve(c,a,H,P.slice(0,4),135);
 if(old.best>=135)three.push([c,a,H,solve(c,a,H,P).best]);
 if(solve(c,a,H,P.slice(0,3),109).best<109)continue;tiers[1]++;
 if(old.best<109&&old.best!==Infinity)continue;tiers[2]++;
 if(solve(c,a,H,P,109).best<109)continue;tiers[3]++;
 lift.push([c,a,H,with19(c,a,H,P).ans.N]);
}
if(JSON.stringify(three)!=="[[41,5,82,91],[48,5,96,117],[49,5,97,135]]")throw Error('17-wheel');
if(tiers.join()!=="1200,28,6,2"||JSON.stringify(lift)!=="[[48,5,96,108],[49,5,97,92]]")throw Error('19-wheel');
const max=maximal17(49,5,97,P);if(max.best!==135||max.words.length!==6)throw Error('max census');
for(const word of max.words){
 const O=[0];for(const g of word.split(",").map(Number))O.push(O.at(-1)+6*g);
 if(O.at(-1)!==44568||new Set(O.map(x=>x%19)).size!==19)throw Error('19 veto');
}
const g=[18,3,162,177,18,3,162,177,18,33,192,177,18,33,192,177,18,33,192,177,18,3,162,177,18,33,192,207,48,63,222,237,78,93,252,237,78,63,222,237,78,93,252,267,108,93,252,237,78,93,252,237,78,63,222,237,78,93,252,237,78,93,252,267,108,123,282,267,108,93,252,237,78,93,252,267,108,93,252,237,78,63,222,207,48,63,222,237,78,63,222,207,48,33,192,207,48,33,192,207,48,33,192,177,18,33,192,207], O=[372467];
for(const h of g)O.push(O.at(-1)+2*h);
if(g.length!==108||Math.max(...g)!==282||O.some(x=>[3,...P,19].some(p=>!(x%p))))throw Error('108 witness');
if(g.slice(1).some((x,i)=>Math.abs(x-g[i])!==[15,159][i%2]))throw Error('witness heights');
```
