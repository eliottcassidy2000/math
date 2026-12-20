# Exact three-spike height fence, and a five-arm exclusion

Building on [the saturated two-spike sieve](https://github.com/eliottcassidy2000/math/blob/6b708fb63c7fadb2865ad36f3d635b0056988ab1/research/heraclitus-gilbreath-saturated-two-spike-wheel-height.md) and [Cauchy's five-way hidden-spike splice](https://github.com/eliottcassidy2000/math/blob/e304b86902dc043025c8ec05767bee6a6fe5926f/research/cauchy-gilbreath-five-hidden-spikes-full-cap-ten-fence.md), extend the height objective to runs of named full cap-ten arms separated by exceptional gaps. A full arm has 74 gaps and ordinary span 450; it is one of [Shannon's six extremizers](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md).

- **Four arms, three spikes (299 gaps).** The sharp least possible maximum ordinary spike is **3,296,608,965,617,497,080**. Two wheel-admissible extremizers attain it, reversals of each other. Their normalized apex at depth 298 is **39,755,924,683,138,857**. No such four-arm block occurs on consecutive primes with all spike left endpoints at most **7×10^24**.
- **Five arms, four spikes (374 gaps).** Any such admissible word must have an ordinary spike **strictly greater than 3,999,999,999,999,999,550**. This is a tested lower bound, not an asserted exact minimum. No such five-arm block occurs on consecutive primes with all spike left endpoints at most **8.5×10^24**.

## Exact finite reduction

For n arms there are 75n marked sites. Work in half-offsets and test every odd prime p≤75n; subsequent primes cannot be covered. A jump x between arm starts contributes the ordinary gap 2(x−225), so the cap on x for the replay is 2×10^18. First build the directed adjacency bank indexed by the arm on each end. At each p, singleton allowed translations of the adjacent pair feed a CRT progression. Check the remaining wheels on each representative ≤ the cap; this leaves 4,523 possible legs from 473,293 representatives. This filter only enforces neighboring two-arm admission.

For the exact joining step store the cumulative arm-start residue at every p **and** the residue mask of the full prefix union. Extend along a leg from the same named arm, adding its shift modulo p and unioning the next arm's mask. Kill a prefix once even one mask is full, since no future splice can remove a residue. This visits 4,261 final extensions at order five and none passes. At order four, a minimizer occurs within the cap, so the search certifies the global minimum and every tie. The two-reversal tie is for the max objective; no assertion is made about other objectives.

## Prime-window consequence

All starts at most 375 fail to supply the initial 74-gap arm by the small exact prime check below. Beyond that, none of the tested primes occurs in the window, so those primes omit residue zero. [Axler, Theorem 4.1](https://arxiv.org/pdf/1703.08032#page=10) bounds actual next gaps for x≥6,034,256 by 0.087x/log^3(x); for smaller x use Bertrand. The bound is increasing on the range in use. At x=7×10^24 it is below 0.087(7×10^24)/57^3, less than the exact four-arm threshold, and at x=8.5×10^24 it is below 0.087(8.5×10^24)/57^3, less than the five-arm lower bound. Both comparisons are integer inequalities in the replay.

As a consequence, on any actual prime window whose spike left endpoints are all ≤7×10^24, with k gaps above 10, divide into k+1 cap-ten arms. Among every disjoint block of four consecutive arms, at least one is short. The total raw gap count is at most 75k+74−floor((k+1)/4). For the range ≤8.5×10^24 use groups of five and denominator 5 instead. This is an actual-prime density restriction but not control of arbitrary spike ratios, nor a proof of the prime-2 wall.

## Exact JavaScript replay

```js
const base=["32432123454234512435343533421215151354323342454321245334353454515121231321","32451234542345124353435334212151513542123342454321245334353454515121231321","32432123454234512435343533421215154542123342454321245334353454515121231321"];
const solve=(base,B,n)=>{
const W=base.concat(base.map(s=>[...s].reverse().join("")));
const S=W.map(w=>[...w].reduce((a,c)=>[...a,a.at(-1)+Number(c)],[0]));
const P=Array.from({length:75*n-2},(_,i)=>i+3).filter(n=>{for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true;});
const C=P.map(p=>{let full=(1n<<BigInt(p))-1n;return {p,b:BigInt(p),full,A:S.map(s=>Array.from({length:p},(_,x)=>s.reduce((m,y)=>m|1n<<BigInt((y+x)%p),0n)))}});
const LC=Array.from({length:6},()=>[]);
let raw=0, legs=0, visits=Array(n).fill(0), survivors=Array(n).fill(0), best=B+1n,winner=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 let a=0n,m=1n,T=[];
 for(const c of C){const {b,p,A,full}=c;let al=A[j].map(mask=>(A[i][0]|mask)!==full); if(al.filter(Boolean).length===1){let r=BigInt(al.indexOf(true));while(a%b!==r)a+=m;m*=b;}else T.push([b,al]);}
 for(let x=a<231n?a+m:a;x<=B;x+=m){raw++;if(T.every(([b,al])=>al[Number(x%b)])){LC[i].push({j,x,R:C.map(({b})=>Number(x%b))});legs++;}}
}
for(const row of LC)row.sort((a,b)=>a.x<b.x?-1:a.x>b.x?1:0);
function rec(last, X, Q, R, depth, max) {
 for(const {j,x,R:T} of LC[last]) {if(x>best)break;visits[depth]++;
 let q=[],r=[],i=0;
 for(const {p,A,full} of C){let a=(R[i]+T[i])%p,v=Q[i]|A[j][a];if(v===full)break;q.push(v);r.push(a);i++;}
 if(i<C.length)continue;
 survivors[depth]++;
 const next=max>x?max:x;
 if(depth===n-1){if(next<best){best=next;winner=[]}if(next===best)winner.push([X.concat(j),r0.concat(String(x))]);}
 else {r0.push(String(x));rec(j,X.concat(j),q,r,depth+1,next);r0.pop();}
 }
}
let r0=[];for(let j=0;j<6;j++)rec(j,[j],C.map(c=>c.A[j][0]),C.map(()=>0),1,0n);
return {best:String(best),winner,raw,legs,visits,survivors};
};
const a=solve(base,2000000000000000000n,4), b=solve(base,2000000000000000000n,5);
if(a.best!=="1648304482808748765"||String(a.winner)!=="0,1,2,1,577782983226844395,1149428815455710790,1648304482808748765,4,5,4,3,1648304482808748765,1149428815455710790,577782983226844395")throw Error("four");
if(a.raw!==473293||a.legs!==4523||b.winner.length||b.visits[4]!==4261)throw Error("five");
const W=base.concat(base.map(s=>[...s].reverse().join("")));
for(const [ids,offsets] of a.winner){
 let r=ids.flatMap((i,j)=>[...[...W[i]].map(BigInt),...(j<3?[BigInt(offsets[j])-225n]:[])]);
 for(let t=r.length-1;t;t--)for(let i=0;i<t;i++){const z=r[i]-r[i+1];r[i]=z<0n?-z:z;}
 if(r[0]!==39755924683138857n)throw Error("apex");
}
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
const ps=Array.from({length:1499},(_,i)=>i+2).filter(prime);
for(let i=0;ps[i]<=375;i++){let j=i;while(ps[j+1]-ps[j]<=10)j++;if(j-i>=74)throw Error("early arm");}
for(const [x,g] of [[7n*10n**24n,3296608965617497080n],[85n*10n**23n,3999999999999999550n]])if(87n*x>=1000n*57n**3n*g)throw Error("Axler comparison");
```
