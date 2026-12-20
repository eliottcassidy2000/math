# The seed from 49,180 erased raw magnitudes: adaptive paired-sum patches

This takes [Heraclitus's row-110 target](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) and [Lagrange's disjoint 2,340-pair sum certificate](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md). Instead of requiring disjoint full backward cones (spacing 111), we pack only the cells that can actually change. The two endpoint receipts or a whole small patch are treated jointly; full cones can overlap substantially.

On the first 262,144 prime half-gaps starting at 3, through prime 3,681,151, a reverse greedy scan certifies **24,590 pairs**, meaning **49,180 individual raw magnitudes** may be replaced by their adjacent pair sum and the two parities. Every selected pair has at least two compatible positive integer splits. The Cartesian product of allowed pair choices contains more than 2^53824 tapes. The actual maximum raw half-gap is 74 and maximum sum of two adjacent half-gaps is 80.

Every compatible completion preserves the leading wall up to row 110, the odd-index binary lane at row 110, and cap 2 on the other lane. The parities of every future cell are independent of the hidden choices. Heraclitus's backward quotas apply to all these seeds and prove the entire row binary by 128, without additional height reads at the seed. No claim about an unbounded prefix.

## Patches and rigorous simultaneous verification

Fix a baseline completion. For each pair with sum S and left parity e, enumerate every positive split (a,S-a) with a=e mod 2. (The right parity is forced by the supplied sum.) Fold just the finite cone reached by that pair, stopping when no entry differs from the baseline or at row110. The support of the patch at depth t is the union of all changed sites across its possible splits.

Accept a patch only if its raw pair is disjoint from every previous pair, all its isolated completions meet the wall and seed conditions, and its support at each row t<110 does not meet or lie adjacent to any already accepted support at that row. At row 110 disjointness alone suffices.

**Why this proves the entire Cartesian product:** By induction on t every cell agrees with the baseline, or with the isolated trajectory of the one selected patch whose support contains it. Each next cell has two neighboring parents; the union-support separation prevents two different patches from influencing those parents simultaneously. Thus its actual value is exactly a previously checked isolated value, and the same rule holds at the next row. This is a sufficient local compatibility criterion, not a claim that all compatible patches must satisfy it.

The construction may use the known full prime tape to choose the pairs. Verification does **not**: in every selected pair use its smallest positive left value of the given parity, and the complementary right value, as the new baseline. Recompute all folds from this representative, and every isolated alternative of every pair. The second pass below verifies the support and seed conditions again from only the retained exact values and the pair sums/parities. Thus no exact erased magnitude is needed to verify the chosen read bank. It is an offline certificate, not an online algorithm for discovering which raw heights to omit without ever measuring them.

## Replay and exact counts

The forward order certifies 24557 pairs (49114 unread magnitudes), with more than 2^53969 completions. The reverse order certifies 24590 pairs (49180 unread magnitudes), with more than 2^53824 completions. Forward may retain more information by entropy despite erasing fewer individual measurements; neither count is an optimum claim.

```js

function pairSum(N,d,order='forward'){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let i=2;i<S.length&&P.length<N+2;i++)if(!S[i]){P.push(i);for(let k=i*i;k<S.length;k+=i)S[k]=1}
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
 function makeRows(raw){
 const row=[raw];for(let t=1;t<=d;t++){let a=row[t-1],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);row.push(b)}
 if(row.some(a=>a[0]>1))throw Error('wall');const seed=row[d],lane=seed.some((x,i)=>i%2===0&&x>1)?1:0;if(seed.some((x,i)=>x>(i%2===lane?1:2)))throw Error('seed');return [row,lane];
 }
 function sim(j,sum,par,row,used,lane){
 let l0=j,r0=j+1,marks=[],x=new Uint8Array(d+4),y=x.slice(),last=0,choices=0;
 for(let a=par?1:2;a<sum;a+=2){let b=sum-a;choices++;if(a===row[0][j]&&b===row[0][j+1])continue;let L=l0,R=r0;x[0]=a;x[1]=b;
 let t=0;
 for(;t<=d;t++){const a=row[t],h=used[t],n=a.length;let l=R+1,r=L-1;
 for(let i=L;i<=R;i++)if(x[i-L]!==a[i]){
 if(h[i]||t<d&&(i>0&&h[i-1]||i+1<n&&h[i+1]))return null;
 if(i===0&&x[i-L]>1||t===d&&x[i-L]>(i%2===lane?1:2))return null;
 marks.push(t*N+i);l=Math.min(l,i);r=Math.max(r,i);
 }
 if(l>r||t===d)break;let nL=Math.max(0,l-1),nR=Math.min(n-2,r);if(nL>nR)break;
 for(let i=nL;i<=nR;i++){let z=i<L||i>R?a[i]:x[i-L],z1=i+1<L||i+1>R?a[i+1]:x[i+1-L];y[i-nL]=Math.abs(z-z1)}
 [x,y]=[y,x];L=nL;R=nR;
 }last=Math.max(last,t);
 }return {marks,last,choices};
 }
 const mark=(v,used)=>{for(let w of v.marks)used[Math.floor(w/N)][w%N]=1;}
 let [row,lane]=makeRows(raw),used=row.map(a=>new Uint8Array(a.length)),groups=[],taken=new Uint8Array(N),bits=0,hist={},last=0;
 for(let i0=0;i0<N-1;i0++){let j=order==='forward'?i0:N-2-i0;if(taken[j]||taken[j+1])continue;let sum=raw[j]+raw[j+1],par=raw[j]&1;if(sum-(par?1:2)<3)continue;
 let v=sim(j,sum,par,row,used,lane);if(v&&v.choices>1){mark(v,used);taken[j]=taken[j+1]=1;groups.push([j,sum,par]);bits+=Math.log2(v.choices);hist[v.choices]=(hist[v.choices]||0)+1;last=Math.max(last,v.last)}
 }
 const rep=raw.slice();for(const [j,sum,par] of groups){rep[j]=par?1:2;rep[j+1]=sum-rep[j]}
 [row,lane]=makeRows(rep);used=row.map(a=>new Uint8Array(a.length));let last2=0;
 for(let [j,sum,par] of groups){let v=sim(j,sum,par,row,used,lane);if(!v)throw Error(['verify',j]);mark(v,used);last2=Math.max(last2,v.last)}
 return {N,d,order,prime:P.at(-1),lane,pairs:groups.length,unread:groups.length*2,bits,hist,last,last2,groups}
}

for(let order of ["forward","reverse"]){let r=pairSum(262144,110,order);if(r.unread!==(order==="forward"?49114:49180)||r.lane!==1||r.prime!==3681151)throw Error(JSON.stringify(r));console.log([r.order,r.pairs,r.unread,r.bits,r.last2,r.hist]);}
```

## Structural dictionary from the archive

* [Optional-prime conflict hypergraph](https://github.com/eliottcassidy2000/math/blob/4ad7205be80c6593c46c07c908d21bbc3c91971a/research/ramanujan-gilbreath-optional-prime-conflict-hypergraph.md): the forbidden pack is a named collision of supports; here the support separation criterion is unconditional, rather than a conditional prime-pattern realization.
* [Toothpick contact tournament](https://github.com/eliottcassidy2000/math/blob/4ad7205be80c6593c46c07c908d21bbc3c91971a/research/tournament-two-arc-selector-toothpick-contact-code.md): distinct formal endpoints are kept through touching geometry. Likewise each pair patch owns its actual changed cells only, not its entire geometric cone.
* [Guarded Zeckendorf/Ferrers determinant cover](https://github.com/eliottcassidy2000/math/blob/4ad7205be80c6593c46c07c908d21bbc3c91971a/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md): independent changes are products exactly when their marked supports are kept in separate orbits. Here separation of changed parents is the literal local-to-global guard.

The result gives a significantly coarser finite seed certificate; it does not yet make the seed form from wholly coarse raw data.
