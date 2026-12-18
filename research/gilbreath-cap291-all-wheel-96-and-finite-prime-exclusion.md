# Full admissibility at cap 291: exact 96 and no prime realization through 10^20

For half-gap cap H≤291 and alternating successive absolute-difference heights a,b=a+c (a≥0 and c≥H/2), the exact **all-prime-wheel** cutoff is **96 half-gaps**. There are six extremal words (three reversal pairs), all with heights (15,159) and actual cap 282; their spans are **27,480, 27,540, 27,660** in prime units. None can occur as a consecutive-prime block starting at or below **10^20**, by exact finite sieve and a small direct check. Thus the actual maximum in that range is at most 95, not claimed attained. The older pair (15,162) has all-wheel maximum 89. The theorem does not address the prime-2 wall.

This extends the [104-gap cutoff through 23](https://github.com/eliottcassidy2000/math/blob/7b2e752ed9332b4743f9563c1d43f1f3661cb357/research/gilbreath-cap291-eight-prime-cutoff104.md) to every prime, rather than applying 29 to one witness. A word of length ≤104 has at most 105 endpoints; no prime >105 can be fully covered, so retaining all primes through 103 suffices. The search passes independent start masks along the *same* folded word. Archival guides: [the signed folded cutoffs](https://github.com/eliottcassidy2000/math/blob/a96f93da67c17dcaacdae35f451b4e33d0c2c00a/research/gilbreath-cap291-exact-six-and-seven-prime-cutoffs.md); [prime tags versus actual realization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md); and [the guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md), where carrying only the named unresolved fibers is not the same as taking their marginal optima.

## Reduction and upper certification

When 3 divides a, a word long enough to contain adjacent complete pairs forces all gaps and b divisible by 3. Normalize as in the old note; for each c use H' = min(97,2c). Of 1,200 normalized height candidates, 32 survive the test at target 84 on 5·7·11, and six survive on 5·7·11·13·17. In (c,a,H') order the survivors and full-wheel maxima are:
```
(41,5,82) <84       (43,5,86) <84
(48,5,96)  96       (49,5,97)  89
(51,10,97)<84       (66,5,97) <84
```
The band 84–104 is therefore sufficient. If 3 does not divide a, the signed mod-three lemma allows at most two periodic parts, each with gap period four, and at most one connector pair. One of 3,5,7,11 does not divide the period advance S: a positive S is ≤8·291 and divisible by 4, whereas 4·3·5·7·11=4620. The quarter-arc bound in the [signed rail proof](https://github.com/eliottcassidy2000/math/blob/deb789cfade6e709f21ba9678205ebf66a626905/research/gilbreath-high-positive-plateau-mod3-two-rails.md) allows at most seven complete periods in either part, hence at most 15 pairs in either part, even with an odd tail pair. One connector pair and two partial ends give at most 64 gaps.

## All six words fail as prime lists through 10^20

Work with explicit endpoint offsets. For each prime p≤499 find all start residues avoiding every offset. Choose primes by increasing ratio of allowed classes to p until their product exceeds 10^20. Refine a single modulus W and residue r by r+Wk with 0≤k<p and the prescribed new phase. At each step the representative can only increase; pruning a representative already above the height bound is exact. At the last step the modulus is above the bound, so the representative is the only possible nonnegative start in its class. The six words have respectively 1,684;14,667;11,747;14,784;11,869;1,673 starts above 499 below the height bound under just the selected primes. All are killed by the remaining p≤499. Prime start at most 499 is treated separately by direct consecutive-prime replay, since a divisible endpoint could then be the wheel prime itself. For comparison, if Dickson holds, any one of the six tuples is realized arbitrarily far out by consecutive primes: use fresh CRT primes greater than the span to kill each unlisted intermediate odd offset, and apply Dickson to the listed admissible forms in the remaining progression. The finite nonrealization is compatible with that conditional statement.

## Replay

Take solve from the [135/108 note](https://github.com/eliottcassidy2000/math/blob/a96f93da67c17dcaacdae35f451b4e33d0c2c00a/research/gilbreath-cap291-exact-six-and-seven-prime-cutoffs.md); append the following. All arithmetic for the finite height sieve is BigInt. A complete traversal produces the six endpoint tuples without listing any assumptions about orientation.
```js
const wheel = function solve(c,a,H,ps,extra,minimum=84,ceiling=104){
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

const Luts=extra.map(p=>Array.from({length:p},(_,k)=>((1n<<BigInt(p))-1n) ^ (1n<<BigInt((p-k)%p))));
const init=Luts.map(v=>v[0]);
const check=(m,R)=>{const z=[];for(let i=0;i<extra.length;i++){const t=m[i]&Luts[i][R%extra[i]];if(!t)return null;z.push(t);}return z;};
function fit(N,all=false){
 let tries=0,wins=0,z0=null,words=new Set;
 function visit(e,x,P,j,m,O,arr){
  if(rec(e,x,P)<j)return false;tries++;
  const I=(P+2*(x+b*e))%W,Q=(P+4*x+2*b)%W;
  m=check(m,O+2*(x+b*e));if(!m||!ok[I])return false;
  arr.push(x+b*e);
  if(j>1){
   m=check(m,O+4*x+2*b);if(!m||!ok[Q]){arr.pop();return false;}
   arr.push(x+b*(1-e));
  }
  if(j<=2){wins++;if(all)words.add(arr.join(','));z0=arr.slice();if(j===2)arr.pop();arr.pop();return !all;}
  for(const y of new Set([x+a,x-a]))if(y>=1&&y<=L&&visit(1-e,y,Q,j-2,m,O+4*x+2*b,arr)){arr.pop();arr.pop();return true;}
  arr.pop();arr.pop();return false;
 }
 for(const e of [0,1])for(let x=1;x<=L;x++)for(const P of U){
  if(rec(e,x,P)>=N&&visit(e,x,P,N,init,0,[]))return {N,tries,wins,g:z0,P,e,x,words:null};
  if(rec(e,x,P)<N-1)continue;
  for(const y of new Set([x+a,x-a]))if(y>=1&&y<=L){
   const prior=y+b*e,A=(P+W-2*prior)%W;if(!ok[A])continue;
   const m=check(init,2*prior);if(m&&visit(e,x,P,N-1,m,2*prior,[prior]))return{N,tries,wins,g:z0,P,e,x,y,words:null};
  }
 }
 return{N,tries,wins,words:[...words]};
}
let lo=minimum-1,hi=ceiling,ans=null,tests=[];
while(lo<hi){const N=(lo+hi+1)>>1,z=fit(N);tests.push([N,z.tries,z.wins]);if(z.wins){lo=N;ans=z;}else hi=N-1;}
return {ans,tests,stats:ans&&fit(ans.N,true)};
};
const P=[5,7,11,13,17], E=[];
for(let p=19;p<=103;p++)if([...P,...E].every(q=>p%q)&&p%2&&p%3)E.push(p);
let t=0,v=0;const A=[];
for(let c=1;c<97;c++)for(let a=0;2*a<c;a++){
 const H=Math.min(97,2*c);
 if(a+c>=H||(a>0&&H-a-c<=a))continue;t++;
 if(solve(c,a,H,P.slice(0,3),84).best<84)continue;v++;
 if(solve(c,a,H,P,84).best<84)continue;
 A.push([c,a,H,wheel(c,a,H,P,E)]);
}
if(t!==1200||v!==32||JSON.stringify(A.map(([c,a,H,z])=>[c,a,H,z.ans?.N??0]))!== '[[41,5,82,0],[43,5,86,0],[48,5,96,96],[49,5,97,89],[51,10,97,0],[66,5,97,0]]')throw Error('wheel');
const top=A[2][3].stats.words, pr=[];
if(top.length!==6||top.some(w=>!top.includes(w.split(',').reverse().join(','))))throw Error('word count or reversal');
for(let p=2;p<=499;p++)if(pr.every(q=>p%q))pr.push(p);
const scores=[],B=10n**20n;
for(const word of top){
 const O=[0];for(const g of word.split(',').map(Number))O.push(O.at(-1)+6*g);
 const rows=pr.map(p=>[p,Array.from({length:p},(_,r)=>r).filter(r=>O.every(x=>(r+x)%p))]);
 const R=rows.slice().sort((a,b)=>a[1].length*b[0]-b[1].length*a[0]);
 const used=new Set(),st=[];let W=1n;
 for(const [p,S] of R){const q=BigInt(p),iv=Array.from({length:p},(_,i)=>i).find(i=>W*BigInt(i)%q===1n);used.add(p);
  st.push([q,W,Array.from({length:p},(_,r)=>S.map(t=>((t-r)*iv%p+p)%p).sort((a,b)=>a-b))]);
  W*=q;if(W>B)break;
 }
 const test=rows.filter(([p])=>!used.has(p)).map(([p,S])=>[BigInt(p),new Set(S)]);
 let count=0;
 function dfs(i,r){
  if(i===st.length){if(r<=499n)return;count++;
   if(test.every(([p,S])=>S.has(Number(r%p))))throw Error('finite survivor '+r);return;}
  const [q,w,bank]=st[i];for(const k of bank[Number(r%q)]){const n=r+w*BigInt(k);if(n>B)break;dfs(i+1,n);}
 }
 dfs(0,0n);scores.push(count);
}
if(scores.join()!=='1684,14667,11747,14784,11869,1673')throw Error('CRT count');
const C=new Uint8Array(30001);for(let p=2;p*p<C.length;p++)if(!C[p])for(let k=p*p;k<C.length;k+=p)C[k]=1;
const odd=[];for(let p=3;p<C.length;p+=2)if(!C[p])odd.push(p);
for(let k=0;odd[k]<=499;k++){
 const G=Array.from({length:96},(_,j)=>(odd[k+j+1]-odd[k+j])/2);
 const h=Math.max(...G),D=G.slice(1).map((g,j)=>Math.abs(g-G[j]));
 if(h<=291&&D.every((d,j)=>d===D[j%2])&&2*Math.abs(D[1]-D[0])>=h)throw Error('small prime survivor');
}
```
