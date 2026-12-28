# Pascal shear prime-unit cutoff = directed double-loop diameter; exact physical counts and prime norm census

The [all-prime Lucas cutoff for multiplicative Pascal shears](https://github.com/eliottcassidy2000/each-problem/commit/5b00d1f111d39c9a72696ce5158bdcc441318a67) proves a finite cutoff but only L<=p-2 in the non-special slope branch. This gives a new sharp additive-geometric solution for that entire branch. Let p be odd prime, s>0 with s mod p not 0,-1, L=floor(m/(s+1)), P_s(m)=∏_{j=0..L} binom(m-sj,j). Lucas gives that for 1<=L<p all factors are units iff, for 1<=j<=L, (m-sj mod p)>=j; the prior proof shows L<p is necessary. The following is exact for all physical rows, including L=0.

## 1. The forbidden triangular bank is an additive generating ball

Put a=s mod p, A={0,a,a+1}⊂F_p. Forbidden residues of m are a j+i, 1<=j<=L,0<=i<j. Substitute j=i+k+1: precisely
m ∈ a + (L-1) A,
where h A means the h-fold sumset, including 0 so that it allows at most h steps. Consequently **m is safe iff dist_{a,a+1}(m-a)>=L** for L>=0, where dist is directed shortest length from0 in Cayley(F_p; a,a+1). Its diameter D_p(a) is the last nonempty *residue* row, and L>D_p(a) is impossible. Multiplying labels by a^{-1} makes this exactly the classical directed double-loop network with steps 1 and 1+a^{-1}. As a varies over non-special residues, normalized step runs bijectively over F_p\{0,1}. This is a literal identification, not a degree-two undirected Moore graph analogy.

By Cauchy–Davenport, |hA|>=min(p,2h+1), hence D_p(a)<=(p-1)/2, sharp iff A is an arithmetic progression for p>=11. Such slopes are a=1,-2,-1/2. Their hA is an interval of length 2h+1 until saturation; last residue row L=(p-1)/2, exactly two safe residues. For non-AP A, [Vosper's inverse theorem](https://doi.org/10.1112/jlms/s1-31.2.200) strengthens the growth: as long as kA has size <=p-2 and k>=2, growth from (k-1)A is at least3 (otherwise A would be AP with common difference). If hA is not full, every earlier sumset through h-1 has size<=p-3 by Cauchy–Davenport, so |(h-1)A|>=3(h-1), and |hA|>=3h-1. Thus D_p(a)<=floor(p/3)+1 for non-AP A. This is sharp for p>=7 at a=2, since h{0,2,3} is {0}∪[2,3h] (integers) and first covers F_p at h=floor(p/3)+1. The affine six-permutation class of {0,1,3} gives the same diameter. At p>=11 the non-AP bound is strictly below the AP extremum. We make no exclusivity claim for this second tier. The previous p−2 bound improves to half p, with a sharp separate third-p bound.

## 2. Exact L-tile and all physical row counts

Classical directed double-loop minimum-distance diagram selects the shortest nonnegative pair (i,j) reaching a residue, ties by smaller j. It is an L-shaped rectangle l×h with upper-right x×y notch, area p=lh−xy, diameter D=l+h−min(x,y)−2. See [J. Zhou, An algorithm to find k-tight optimal double-loop networks, Ars Combinatoria 98 (2011), pp.423–432, Section2 Lemma2](https://combinatorialpress.com/article/ars/Volume%20098/volume-98-paper-36.pdf#page=1). The distance polynomial is therefore exactly

F(z)=((1-z^l)(1-z^h)-z^(l-x+h-y)(1-z^x)(1-z^y))/(1-z)^2.

For every L, #safe residues is S_L=Σ_{j>=L}[z^j]F(z). This is the whole residue fingerprint, not just the cutoff. The sum of distances is 
T=lh(l+h−2)/2 − xy(l+h−1−(x+y)/2).

For a fixed non-special residue t∈{1,...,p-2}, let N_p(s) be the number of nonnegative physical rows m with p-unit P_s(m). For s=t+kp,

N_p(s+p)−N_p(s)=Σ_{L=0}^D S_L=p+T.

Reason: each physical block m∈[(s+1)L,(s+1)(L+1)−1] has the same starting residue for s and s+p, and becomes longer by exactly one full period p. This gives exact affine dependence on the lifted slope, not an asymptotic count. When s+1>=p every last distance-D residue occurs in the final block, so the last physical m is (s+1)(D+1)−1−δ, where δ is the smallest nonnegative backward offset from that block's endpoint into the set of distance-D residues shifted by t. δ depends only on t,p. At a smaller slope the final residue block might miss, so use the explicit block intersection, never assert the residue cutoff is attained physically without checking. Example p=13, t=2, tile(3,5,1,2), D=5, T=34. Physical counts at s=2,15,28,41 are 16,63,110,157, increment47; last rows16,94,172,250. The two distinct dimensions in the L-tile are a marked geometric dictionary, not a claim that a scalar row determines a unique tournament tiling.

## 3. Exact prime optimum and excess as a norm defect

Minimizing D over non-special shear residues is exactly the minimum directed double-loop diameter for order p. The classical lower bound is ceil(sqrt(3p))−2; the L-shape makes it explicit. Write K=D+2, m=min(x,y), z=|x−y|, Δ=l−h. Area identity gives

**4(K²−3p)=(K−3m)²+3Δ²+12mz.**

Thus the gap from sqrt(3p) is a norm defect plus notch imbalance. This is the precise Eisenstein-type two-square ledger (including the indispensable mixed term). The square defect is nonnegative and gives the lower bound without assuming an undirected degree-two Moore graph. For a prime area p, the cited L-shape realizability criterion l>y,h>=x, gcd(h,y)=1 has its gcd automatic for positive interior notch dimensions; a common factor must divide p. Normalize the two generator steps by the relation l−y b≡0, -x+h b≡0 mod p, i.e. b=l/y and original shear residue a=1/(b−1). Both are units. Nondegenerate tile has l,h>=2, 0<x<l,0<y<h; for canonical tie choice l>y,h>=x. Hence exact constructive minimum search: increase K from ceil(sqrt(3p)); enumerate m in [(K−sqrt(R))/3,(K+sqrt(R))/3] where R=4(K²−3p), z with 12mz<=R−(K−3m)², and Δ²=(R−(K−3m)²−12mz)/3. Check parity and shape inequalities, then construct b and a. Every possible shortest-distance diagram contributes such a certificate, while each accepted tile realizes a network by the cited criterion. The area-prime case rules out zero notch (a rectangle of prime area with both dimensions>=2). Direct shortest-distance replays independently validate the first-gap witnesses.

Exact scan: all 78,497 odd primes through 1,000,000. Number by excess k=D−(ceil sqrt(3p)−2): 0:37916; 1:31864; 2:7584; 3:1093; 4:39; 5:1. First primes at excess 1,2,3,4,5 are 53,463,5693,101467,526429 respectively. The previously published L-tile literature also lists 526429 among difficult 5-tight orders; the new contribution is this prime-restricted Pascal-shear census and its exact norm/row correspondence. The finite scan is not an asymptotic assertion or an unrestricted prime result.

```json
{"large":{"limit":1000000,"ct":78497,"hist":{"0":37916,"1":31864,"2":7584,"3":1093,"4":39,"5":1},"first":{"0":{"p":3,"D":1,"gap":0,"l":2,"h":2,"x":1,"y":1},"1":{"p":53,"D":12,"gap":1,"l":9,"h":6,"x":1,"y":1},"2":{"p":463,"D":38,"gap":2,"l":23,"h":21,"x":4,"y":5},"3":{"p":5693,"D":132,"gap":3,"l":81,"h":78,"x":25,"y":25},"4":{"p":101467,"D":554,"gap":4,"l":353,"h":347,"x":144,"y":146},"5":{"p":526429,"D":1260,"gap":5,"l":817,"h":793,"x":348,"y":349}},"records":[{"p":3,"D":1,"gap":0,"l":2,"h":2,"x":1,"y":1},{"p":53,"D":12,"gap":1,"l":9,"h":6,"x":1,"y":1},{"p":463,"D":38,"gap":2,"l":23,"h":21,"x":4,"y":5},{"p":5693,"D":132,"gap":3,"l":81,"h":78,"x":25,"y":25},{"p":101467,"D":554,"gap":4,"l":353,"h":347,"x":144,"y":146},{"p":526429,"D":1260,"gap":5,"l":817,"h":793,"x":348,"y":349}]},"witness":[{"p":3,"D":1,"gap":0,"l":2,"h":2,"x":1,"y":1,"normalizedStep":2,"shearResidue":1,"diameter":1},{"p":53,"D":12,"gap":1,"l":9,"h":6,"x":1,"y":1,"normalizedStep":9,"shearResidue":20,"diameter":12},{"p":463,"D":38,"gap":2,"l":23,"h":21,"x":4,"y":5,"normalizedStep":375,"shearResidue":26,"diameter":38},{"p":5693,"D":132,"gap":3,"l":81,"h":78,"x":25,"y":25,"normalizedStep":1825,"shearResidue":1932,"diameter":132},{"p":101467,"D":554,"gap":4,"l":353,"h":347,"x":144,"y":146,"normalizedStep":47956,"shearResidue":25490,"diameter":554},{"p":526429,"D":1260,"gap":5,"l":817,"h":793,"x":348,"y":349,"normalizedStep":271513,"shearResidue":457814,"diameter":1260}]}
```
96 primes through509, 22,354 slope cases verified against literal distance-shell enumeration, all L-tile geometry and count moments agree. The norm search finds the same minimum using only1728 reconstructed candidates, at most66 per prime. 227,560 physical m checks compare one-digit Lucas predicate, tile distances, affine row counts, and final-row recovery.

## Replay
```js
function distances(p,s){
 let d=new Int32Array(p);d.fill(-1);const pairs=Array(p),queue=new Int32Array(p);d[0]=0;queue[0]=0;let head=0,tail=1;
 // canonical minimal distance, smaller j first: enumerate triangle shells
 let seen=1,h=0,maxI=0,maxJ=0; pairs[0]=[0,0]
 while(seen<p){h++;for(let j=0;j<=h;j++){let i=h-j,r=(s*i+(s+1)*j)%p;if(d[r]>=0)continue;d[r]=h;pairs[r]=[i,j];seen++;maxI=Math.max(maxI,i);maxJ=Math.max(maxJ,j)}}
 return {D:h,d,pairs,maxI,maxJ}
}
function tile(p,s){let r=distances(p,s),l=r.maxI+1,h=r.maxJ+1,rows=Array(h).fill(0);for(let [i,j]of r.pairs)rows[j]=Math.max(rows[j],i+1);let y=0,x=0;for(let j=h-1;j>=0&&rows[j]<l;j--){y++;x=l-rows[j];}if(rows.some((v,j)=>v!==(j<h-y?l:l-x)))throw Error("not L");let area=l*h-x*y,D=l+h-Math.min(x,y)-2,sum=l*h*(l+h-2)/2-x*y*(l+h-(x+y)/2-1),actual=[...r.d].reduce((a,b)=>a+b,0);if(area!==p||D!==r.D||sum!==actual)throw Error("tile formula");let hist=Array(D+1).fill(0);for(let d of r.d)hist[d]++;let safe=hist.map((_,L)=>hist.slice(L).reduce((a,b)=>a+b,0));return {...r,l,h,x,y,sum,hist,safe}}
function census(max){let rows=[],checks=0;for(let p=3;p<=max;p+=2){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).some(j=>p%j===0))continue;let min=Infinity,best=[],mx=-1,mxs=[],nonmax=-1,second=[];for(let s=1;s<p-1;s++){let r=tile(p,s);checks++;let ap=s===1||s===p-2||s===(p-1)/2;if(r.D>Math.floor(p/2)||(!ap&&r.D>Math.floor(p/3)+1))throw Error("cutoff");if(r.D<min){min=r.D;best=[]}if(r.D===min)best.push(s);if(r.D>mx){mx=r.D;mxs=[]}if(r.D===mx)mxs.push(s);if(!ap){if(r.D>nonmax){nonmax=r.D;second=[]}if(r.D===nonmax)second.push(s)}}if(min<Math.ceil(Math.sqrt(3*p))-2)throw Error("DLN minimum");rows.push({p,min,lower:Math.ceil(Math.sqrt(3*p))-2,best,mx,mxs,nonmax,second})}
return {checks,rows}}
function normSearch(p){
 let tests=0,solutions=[];function inv(a){let x=1,b=p-2;for(;b;b>>=1,a=a*a%p)if(b&1)x=x*a%p;return x}
 for(let K=Math.ceil(Math.sqrt(3*p));K<=p;K++){let R=4*(K*K-3*p),sqrt=Math.floor(Math.sqrt(R)),minM=Math.max(1,Math.ceil((K-sqrt)/3)),maxM=Math.floor((K+sqrt)/3),found=new Map;
 for(let m=minM;m<=maxM;m++){let A=R-(K-3*m)**2;for(let z=0;12*m*z<=A;z++){let d=(A-12*m*z)/3;if(!Number.isInteger(d))continue;let dd=Math.round(Math.sqrt(d));if(dd*dd!==d)continue;for(let delta of new Set([dd,-dd])){let l=(K+m+delta)/2,h=(K+m-delta)/2;if(!Number.isInteger(l)||l<2||h<2)continue;for(let [x,y]of [[m,m+z],[m+z,m]]){if(x>=l||y>=h||l<=y||h<x||l*h-x*y!==p)continue;let b=l*inv(y)%p;if(b<=1||b*h%p!==x%p)continue;let s=inv(b-1);if(s<1||s>=p-1)continue;tests++;let D=distances(p,s).D;if(D<=K-2)found.set(s,[l,h,x,y])}}}}
 if(found.size)return {p,D:K-2,tests,solutions:[...found.entries()]}
 }
 throw Error("not found")
}
function primeNormFast(p){
 for(let K=Math.ceil(Math.sqrt(3*p));K<=p;K++){let R=4*(K*K-3*p),sqrt=Math.floor(Math.sqrt(R)),minM=Math.max(1,Math.ceil((K-sqrt)/3)),maxM=Math.floor((K+sqrt)/3);
 for(let m=minM;m<=maxM;m++){let A=R-(K-3*m)**2;for(let z=0;12*m*z<=A;z++){let d=(A-12*m*z)/3;if(!Number.isInteger(d))continue;let dd=Math.round(Math.sqrt(d));if(dd*dd!==d)continue;for(let delta of new Set([dd,-dd])){let l=(K+m+delta)/2,h=(K+m-delta)/2;if(!Number.isInteger(l)||l<2||h<2)continue;for(let [x,y]of [[m,m+z],[m+z,m]])if(x<l&&y<h&&l>y&&h>=x&&l*h-x*y===p)return {p,D:K-2,gap:K-Math.ceil(Math.sqrt(3*p)),l,h,x,y}}}}
 }throw Error("not found");
}
function replayMax(limit){let sieve=new Uint8Array(limit+1),ct=0,first={},hist={},maxGap=-1,records=[];for(let p=2;p<=limit;p++)if(!sieve[p]){for(let q=p*p;q<=limit;q+=p)sieve[q]=1;if(p<3)continue;let r=primeNormFast(p);ct++;hist[r.gap]=(hist[r.gap]||0)+1;if(first[r.gap]===undefined)first[r.gap]=r;if(r.gap>maxGap){maxGap=r.gap;records.push(r)}}return {limit,ct,hist,first,records}}
console.log(census(509).checks);
console.log(replayMax(1000000));
```

## Transfer and boundary
The [deterministic Pascal borrow row test](https://github.com/eliottcassidy2000/abstract-structures/commit/5686867c8d4cd8faac865fa9b7dac3264a7e9cf8) is a fixed-row object; here the forbidden columns become a triangular ball with a genuine minimum-distance L-tile, while the physical m block retains the residue mark. The [prime-unit criterion](https://github.com/eliottcassidy2000/each-problem/commit/5b00d1f111d39c9a72696ce5158bdcc441318a67) remains necessary for the special p-divisible slopes; our new sharp all-row theorem handles the non-special case exactly. For the Gilbreath program this gives precise Lucas AND-wall exhaustion in a Pascal model, **not** control of actual prime differences or proof of Gilbreath. The source's product differs from the Proth product and from the user's signed tournament matrix multiplication; the exact bridge is to degree-two directed Cayley diameters and L-shaped marked tiles.
