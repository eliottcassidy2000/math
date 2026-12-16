# The 11-wheel recurrent core: growth and a transient first exclusion

**Scope.** The exact unit-difference branch of the Gilbreath prime-gap model, with the wheel through 11. This is neither a consecutive-prime frequency estimate nor a proof of Gilbreath. The previous local study was the [first wheel-13 exclusion at 35 vertices](https://github.com/eliottcassidy2000/math/blob/930299e7f3602ccb0f025fd83e0e6656a02ebff8/research/littlewood-gilbreath-wheel13-first-exclusion-35.md); see also the [explicit repair study](https://github.com/eliottcassidy2000/abstract-structures/blob/addba0694c387263c53094090ae4386e2a826cf4/concepts/guarded-computation/gilbreath-wheel13-repairs-two-through-four-defects-and-suffix-phase.md). Unlike a finite repair count, the following invariant concerns all lengths at one fixed wheel.

Write successive odd candidate positions as x_i with x_(i+1)-x_i=2g_i. Requiring successive positive half-gaps to differ in absolute value by 1 gives x_(i+2)=2x_(i+1)-x_i+2s_i with s_i in {−1,+1}. A state is an ordered pair (a,b) of units modulo 1155=3·5·7·11. Keep the signed edge to (b,2b−a+2s) precisely when the third position is a unit. Conversely, every finite graph path lifts to a positive half-gap sequence: choose the initial gap in its residue class (2 is invertible), large enough to keep all later gaps positive. No assertion about primality follows.

## Growth and which data are lost

There are 230400 states. The SCC histogram (size : number) is 1 : 146666, 2 : 79, 4 : 63, 6 : 12, 10 : 2, 83232 : 1. All components below size 10 are isolated vertices internally or directed cycles. The size-10 components have period 4 and radii in [1.189207115002,1.189207115003]. The large component has period 1 and radius in [1.224480811920,1.228368449629]. Thus it alone sets exponential growth, strictly below the analogous 105-wheel rate (the same replay with 105 and 1000 iterations yields [1.271663282,1.273116756], with outward rounding to nine decimals).

The same growth rate applies to the number of distinct mod-3 residue words of candidate positions, not just joint path/phase counts. The first two residues and the sequence of signs determine the entire word mod 3. In reverse, each triple determines the sign because +2 and −2 differ mod 3. A word therefore has at most 1155² graph realizations, independent of length. This bounded loss does not say that phase fibers are uniformly distributed. In CRT coordinates the transfer operator is the sum of the two tensor products of local signed partial permutations: taking the tensor product of the local sums would allow the signs to disagree across primes and count a different language.

The restriction to periodic positive half-gap sequences does not lower the exponential rate at this fixed wheel. In the unique maximal component, take a state u and its negative −u; negation preserves the component and reverses every sign. Fix a connector P from u to −u. Among loops of a given length t at u, group by the sum of their signs, at most 2t+1 groups. For any two loops A,B in the largest group, concatenate A, P, −B, −P. The total sign is zero, and the two original sign words can be read at fixed offsets. This gives exponentially as many distinct balanced words at length 2t+2|P| at the same rate along these lengths, since loops at u grow at the Perron rate. The half-gap returns to its original integer value at the end of every such word, so a sufficiently high lift gives a positive periodic gap sequence, with all candidate positions coprime to the wheel. The cap may grow with the period and larger primes can obstruct.

## The first 13-wheel exclusion is transient in this presentation

For the known first 35-vertex word, the only 1155-wheel seed pairs are (94,106), (199,211), (304,841). All three start outside the maximal component and finish inside it. Negation and path reversal give the other three forbidden words; the latter exchanges entry and exit. Consequently none of the four occurs on a path staying within the maximal component, and deleting only the four shortest forbidden words cannot change this wheel's exponential growth. That does not show that imposing prime 13 at all lengths leaves growth unchanged.

## Reproducible finite check

SCCs use two DFS passes. Period is the gcd of depth(u)+1−depth(v) over internal edges. For a component with adjacency A, floating iteration of I+A merely *proposes* a positive integer vector v after rounding. The bound is verified by integer division, using min (Av)_i/v_i ≤ ρ(A) ≤ max (Av)_i/v_i. All interval endpoints below use outward floor/ceiling.

```js
function make(W){function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}const U=Array.from({length:W},(_,i)=>i).filter(i=>gcd(i,W)===1), n=U.length,N=n*n;
const I=new Int32Array(W).fill(-1);U.forEach((x,i)=>I[x]=i);let E=new Int32Array(N*2).fill(-1),F=new Int32Array(N*2).fill(-1);const m=x=>(x%W+W)%W;
for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let e=0;e<2;e++){const z=(e?2:-2),i=a*n+b,c=I[m(2*U[b]-U[a]+z)],s=I[m(2*U[a]-U[b]+z)];if(c>=0)E[2*i+e]=b*n+c;if(s>=0)F[2*i+e]=s*n+a;}
const seen=new Uint8Array(N),order=[];for(let i=0;i<N;i++)if(!seen[i]){let s=[i];while(s.length){const x=s.pop();if(x<0){order.push(-1-x);continue;}if(seen[x])continue;seen[x]=1;s.push(-1-x);for(let e=0;e<2;e++){let y=E[2*x+e];if(y>=0&&!seen[y])s.push(y);}}}
const cid=new Int32Array(N).fill(-1),cc=[];
for(let j=N-1;j>=0;j--){const u=order[j];if(cid[u]>=0)continue;const c=[],k=cc.length,s=[u];cid[u]=k;while(s.length){const x=s.pop();c.push(x);for(let e=0;e<2;e++){let y=F[2*x+e];if(y>=0&&cid[y]<0){cid[y]=k;s.push(y);}}}cc.push(c);}
let hist={};for(const c of cc)hist[c.length]=(hist[c.length]??0)+1;
const major=cc.sort((a,b)=>b.length-a.length);
return {hist,E,cid,major,U};}
function certify(E,cid,c,iter) {
 const id=cid[c[0]], n=c.length, pos=new Int32Array(cid.length).fill(-1);
 c.forEach((x,i)=>pos[x]=i);
 const L=new Int32Array(n), R=new Int32Array(n);
 c.forEach((x,i)=>{L[i]=E[2*x]<0?-1:pos[E[2*x]]; R[i]=E[2*x+1]<0?-1:pos[E[2*x+1]];});
 let A=new Float64Array(n+1).fill(1), B=new Float64Array(n+1);
 A[n]=0; for(let i=0;i<n;i++){if(L[i]<0)L[i]=n;if(R[i]<0)R[i]=n;}
 for(let j=0;j<iter;j++){let max=0;for(let i=0;i<n;i++){const v=A[i]+A[L[i]]+A[R[i]];B[i]=v;if(v>max)max=v;}const scale=1/max;for(let i=0;i<n;i++)B[i]*=scale;[A,B]=[B,A];}
 const D=10n**12n, F=Array.from(A,x=>BigInt(Math.round(x*1e40)));let lo=2n*D,hi=0n;
 if(F.slice(0,n).some(x=>x<=0n))throw Error("zero certificate");
 for(let i=0;i<n;i++){const d=F[i],t=D*(F[L[i]]+F[R[i]]), l=t/d,h=(t+d-1n)/d;if(l<lo)lo=l;if(h>hi)hi=h;}
 const depth=new Int32Array(n).fill(-1), q=[0];depth[0]=0;let p=0;function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
 for(let k=0;k<q.length;k++){const i=q[k];for(const y of [L[i],R[i]]){if(y===n)continue;if(depth[y]<0){depth[y]=depth[i]+1;q.push(y);}else p=gcd(p,Math.abs(depth[i]+1-depth[y]));}}
 return [n,p,lo.toString(),hi.toString()];
}
const {hist,E,cid,major,U}=make(1155);
console.log(hist);
for(const c of major.filter(c=>c.length>=10)) console.log(certify(E,cid,c,c.length>10?5000:200));
for(const c of major.filter(c=>c.length<10)) for(const x of c) {
 const internal=Number(cid[E[2*x]]===cid[x])+Number(cid[E[2*x+1]]===cid[x]);
 if(internal!==Number(c.length>1)) throw Error("small SCC");
}
const word="11221212121212212212112211212121121",
      N=U.length,id=cid[major[0][0]], seeds=[];
for(let i=0;i<cid.length;i++){
 const a=U[Math.floor(i/N)],b=U[i%N];
 if(a%3!==+word[0]||b%3!==+word[1])continue;
 let x=i;
 for(let j=2;j<word.length&&x>=0;j++){
   const e=E[2*x], f=E[2*x+1];
   x=e>=0&&U[e%N]%3===+word[j]?e:f;
   if(x>=0&&U[x%N]%3!==+word[j])x=-1;
 }
 if(x>=0)seeds.push([a,b,cid[i]===id,cid[x]===id]);
}
console.log(seeds);
```

## Prime 13 does strictly lower the growth rate

The first obstruction that stays in the large component has between 36 and 42 candidate vertices. The upper end is a witness, not a sharpness claim. Start at (967,614) and take the sign word `1111111100011111110101111111000111110011` (1 means +2 acceleration, 0 means −2). This path stays in the large component and ends at (452,139); mod 13 every one of the 144 nonzero starting pairs hits zero. The elementary replay below uses the preceding code.

```js
const S="1111111100011111110101111111000111110011";
let x=U.indexOf(967)*U.length+U.indexOf(614);
for(const c of S){
 x=E[2*x+(+c)];
 if(cid[x]!==id) throw Error("not recurrent");
}
if(U[x/U.length|0]!==452||U[x%U.length]!==139) throw Error("bad end");
for(let a=1;a<13;a++) for(let b=1;b<13;b++){
 let x=a,y=b;
 for(const c of S){
  [x,y]=[y,(2*y-x+(c==="1"?2:-2)+13)%13];
  if(y===0)break;
 }
 if(y!==0)throw Error("bad local exclusion");
}
```

For the strict rate loss, from every state of the large component choose a path to (967,614), follow the forbidden block, and pad to a common length L. Padding is possible since every state has an internal successor. In each row, the transfer matrix counting once per L steps with this block forbidden loses at least one positive contribution from the full length-L transfer matrix. Applied to a positive Perron vector of the original component, this gives strict entrywise inequality with the original Perron growth raised to L. Taking the maximum ratio bounds the new block-count growth strictly below that original rate. All smaller SCCs already had strictly smaller rate, and paths can move between SCCs at most a bounded number of times, so the global rate strictly decreases at 13 as well. This does not estimate how large the decrease is or bound actual prime run lengths.
