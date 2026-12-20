# Five erasures: a short Gram obstruction at 25 lanes

Following [Shannon's exact four-erasure optimum](https://github.com/eliottcassidy2000/math/blob/cc9b6ff14d807d8b2e576a1049ef19e32e971ca3/research/shannon-elliptic-four-erasure-exact-24-two-port-lift.md), the unrestricted nine-name bank resisting five whole-lane erasures has **26 or 27 lanes**. The upper bound is [Hardy's cyclic 27-lane bank](https://github.com/eliottcassidy2000/math/blob/857b1ab72aa145ddc8904932042fdaf51f3dbecb/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md). The lower bound uses the standard classified binary residual, followed by a Gram-rank contradiction, not a search over 25-lane banks.

Let the nine independent named rows be indexed by their supports. Off each support, the projection of the other eight named rows must have minimum distance at least six. Therefore every named row weighs at least six. Any pair of named supports meets in at most the smaller size minus six. A residual code at distance six must have length at least 17: otherwise puncture, then pad with zeros if necessary, to obtain a [16,8,≥5] code with a zero coordinate. This contradicts the unique full-support [16,8,5] code (and the optimal distance five) in [Bouyuklieva and Dzhumalieva-Stoeva, Table A6 and discussion](https://www.mdpi.com/2227-7390/13/15/2491). In particular at n=25 the named weights are six, seven, or eight.

## From support packing to full Gram rank

Let a,b,c be the counts of weights six, seven, eight. The weight-six supports are disjoint from every other support. Delete their 6a sites. The remaining b+c rows make s=7b+8c incidences across n'=25−6a sites. Convexity requires at least n'·q(q−1)/2+rq shared row pairs, where s=n'q+r with 0≤r<n'. But the rows can afford at most binom(b+c,2)+binom(c,2) shared pairs, since extra intersection is available only between two eights. Testing the 55 nonnegative profiles a+b+c=9 leaves only (0,0,9). The same incidence check at n=26 rules out weight six and leaves 16 weight profiles (not 16 code candidates).

All named rows thus have weight eight if n=25. For every named row R, its outside projection is the unique [17,8,6] code, the even parity extension of the shortened [16,8,5] QR code. The same primary source identifies it as LCD, i.e. its binary inner product is nondegenerate. The short replay below checks both parity and Gram rank directly on the explicit residual. Every other named row has even outside weight and even total weight, hence meets R evenly. Applying this to all R shows the full nine-row code is self-orthogonal.

Fix R. Choose any eight independent outside vectors and lift them into the full code. Their inside coordinates have even weight, and their inside Gram matrix has rank at most six: the length-eight even-weight subspace has the all-ones vector as its one-dimensional radical, and therefore has polar rank six. By self-orthogonality the inside and outside Gram matrices coincide over F₂. But the outside matrix has rank eight, contradiction. Shorter banks would extend to 25 by adding distinct unused nonzero columns, so none is feasible either.

## Independent overlap and restricted attempt toward 26

[Euclid independently obtained the same 25-lane Gram obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/2a7d5071b062648b57957badcf37360c40e7ecde/abstract-concepts/elliptic-five-erasure-25-parity-gram-obstruction.md). The trade check below is separate.

I also enumerated the twelve cyclic 27-lane sets with five-erasure distance, matching Hardy. No two-deletion/one-insertion trade on any of them reaches a 26-bank **with the nine names fixed**. Of the 4,212 deletion pairs, 4,158 already leave a projected word at distance four, incurable with one column. For the other 54, exhaust all 511 nonzero insertions subject to distinctness; none hits every projected word left at distance five. This does not cover rebasing the named rows or unrelated 26-lane banks.

Neither the finite bank result nor this restricted trade test gives rational rank from traces.

### Incidence and Gram replay

~~~js
const choose2=n=>n*(n-1)/2;
function profiles(n){
 let W=[];
 for(let a=0;a<=9;a++)for(let b=0;a+b<=9;b++)for(let c=0;a+b+c<=9;c++){
  const d=9-a-b-c,h=n-6*a,s=7*b+8*c+9*d;
  if(h<=0||(n===25&&d))continue;
  const q=Math.floor(s/h),r=s%h;
  if(h*choose2(q)+r*q<=choose2(b+c+d)+choose2(c+d)+choose2(d))W.push([a,b,c,d]);
 }
 return W;
}
if(String(profiles(25))!=="0,0,9,0"||profiles(26).length!==16||profiles(26).some(x=>x[0]))throw Error("incidence");
const wt=x=>x?1+wt(x&(x-1)):0, rows=Array.from({length:8},(_,i)=>(313<<i)|65536);
for(let a=1;a<256;a++){
 const x=rows.reduce((u,r,j)=>u^((a>>>j&1)?r:0),0);
 if(wt(x)<6||wt(x)%2)throw Error("residual");
 if(rows.every(r=>wt(r&x)%2===0))throw Error("outside radical");
}
~~~

### Cyclic trade replay

~~~js
function replay(){
const wt=x=>x?1+wt(x&(x-1)):0, P=Array.from({length:512},(_,i)=>wt(i)&1);
const norm=x=>Math.min(...Array.from({length:9},(_,i)=>((x<<i)|(x>>(9-i)))&511));
const orb=x=>[...new Set(Array.from({length:9},(_,i)=>((x<<i)|(x>>(9-i)))&511))];
const O=Array.from({length:511},(_,i)=>i+1).filter(x=>norm(x)===x).map(orb);
const W=O.map(L=>Array.from({length:255},(_,i)=>L.reduce((s,x)=>s+(1-(x&1))*P[x&((i+1)<<1)],0)));
const bank=[];const S=Array(255).fill(0);
function gen(i,k,os){if(k===27){if(Math.min(...S)>=6)bank.push(os.flatMap(o=>O[o]));return}
for(let a=i;a<O.length;a++)if(k+O[a].length<=27){for(let z=0;z<255;z++)S[z]+=W[a][z];gen(a+1,k+O[a].length,[...os,a]);for(let z=0;z<255;z++)S[z]-=W[a][z];}}
gen(0,0,[]);
const B=Array.from({length:9},(_,d)=>Array.from({length:511},(_,z)=>z+1).filter(z=>!((z>>d)&1)).map(z=>Array.from({length:512},(_,x)=>!((x>>d)&1)&&P[x&z]?1:0))).flat();
const out=[];let candidates=0,pairReject=0,repair=0;
for(const L of bank){const T=B.map(r=>L.reduce((s,x)=>s+r[x],0));if(Math.min(...T)!==6)throw Error('bank');
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const tight=[];let bad=false;
 for(let q=0;q<B.length;q++){const v=T[q]-B[q][L[i]]-B[q][L[j]];if(v===4){bad=true;break;}if(v===5)tight.push(q);}
 if(bad){pairReject++;continue;} candidates++;
 for(let x=1;x<512;x++)if((!L.includes(x)||x===L[i]||x===L[j])&&tight.every(q=>B[q][x])){repair++;let R=L.filter((_,z)=>z!==i&&z!==j).concat(x);out.push({L,deleted:[L[i],L[j]],x,R});break;}
}}
return {banks:bank.length,pairReject,candidates,repair,witness:out[0]};
}
console.log(replay());
~~~
