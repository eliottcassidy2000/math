# A single candidate source for the remaining height-six wall branch

**Exact address decoder, not a proof that the candidate cannot occur.** For a hypothetical first orange arrival 6→2 at the prime-3 wall, [Euler's terminal collar](https://github.com/eliottcassidy2000/abstract-structures/blob/48e23da31407487d90471d63c7fcb572d6c5fba9/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) selects the rightmost height-3 cone at the last earlier black depth s. The final first-failure arm extends it at cost 1 and then stays at 2. Here is a decoder for **all three possible entrances** to that height-3 cone from a source 6. It uses one modulus-3 boundary trace for the time of entry, ordinary Rule 90 for the 3 phase, and a row of mod-8 labels followed by Rule 90 for the preceding 4 phase. It does not assume RH or recover a positive even charge from its parity.

## 1. Time and branch from one second-column trace

Work inside the chosen terminal cone T on s+1 top gaps. The actual positive apex is required to be 3. Let e be the first row in T entirely divisible by 3. If no positive row of T satisfies this, reject the proposed apex. If e≥1, row r=e−1 is constant at c=1 or 2 modulo 3. This follows from |a−b|≡0 mod 3 iff a≡b mod 3. By the [forced-gcd identity](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), the whole row search can be replaced by the following boundary observation: take the path to the leftmost leaf, which skips column one in each row 0,…,s−1. Its last nonmultiple of 3 is exactly at row r, and its residue is c. If no such nonmultiple occurs and the apex is divisible by 3, even the top row is divisible by 3. Obtaining the true mod-3 boundary trace still needs honest comparison marks or integer computations. Identifying the address once that trace is known does not.

For a positive ancestor of height 6 to reach height 3 its entire bill is 3. If it first pays 3 and lands at 3, all later charges are zero and the top cone is already divisible by 3: this is e=0. Otherwise its last payment comes from height 4 or 5, with charge 1 or 2. Thereafter all skips are zero, hence that last payment is exactly at r by the gcd identity. The residue c identifies the previous height without ambiguity: c=1 is height 4 and c=2 is height 5. This is [Heraclitus’s exact residue test](https://github.com/eliottcassidy2000/math/blob/77e34190fcbcdca895ec115b693babd8482b2082/research/heraclitus_gilbreath_six_to_two_early_height_three_nested_marker_20261214.md) used as a switch in the decoder, not just as a rejection flag.

## 2. The outgoing address at each level

Follow the unique odd-parent inner route toward the appropriate entry row. The parity of the actual cone is obtained from the top by Rule 90. Whenever one reaches height 3 via zero charges, the chosen parent is odd and the skipped sibling even.

* **e=0:** stop at row one. A 6-source must have paid 3 at the first step. Among the two top parents of that row-one cell, the even one is the only candidate (6 versus 3).
* **c=2:** follow the odd route to row r+1, and take its odd parent back to row r (5 versus 2). The initial 5 was entered by paying 1 at row zero, so the top pair is (6,1) in either order. Its zero-charge plateau forces every top gap in that subcone to be 1 mod 5; the [mod-5 fence](https://github.com/eliottcassidy2000/math/blob/7c90506922bd6ac51f1b447380cbbd854889394b/research/gilbreath_height_six_phase_births_and_modular_cluster_fence_20261214.md) gives r≤2. The remaining one or two steps are checked exactly in that shallow cone.
* **c=1:** follow the odd route to row r+1, then take the **even** parent back to row r (4 versus 1). The height-4 plateau began by row 3. Set b=min(r,3). Throughout the selected parent's row-b support all heights must be divisible by 4: the rest of that ancestry after row b is zero-charge. Reject if this fails. Divide this row-b block by 4 and keep its parity, obtainable from row-b values mod 8. Its target bit at row r must be odd (the desired 4 divided by 4). Follow the unique odd parent in this **scaled** Rule 90 triangle back to the named row-b cell. Take exact larger parents through the at most three remaining steps.

Each test names at most **one** top source. The two-phase switch for height 5 was between heights 3 and 2. Here the radius-three mod-8 base determines the earlier 4 phase even though an ordinary parity decoder sees the entire phase as zero. The initial height-5 phase, if present before entering 4, is already inside the at-most-three shallow steps by the mod-5 fence. This agrees with the physical divider-run provenance rules in [Euler’s position lift](https://github.com/eliottcassidy2000/abstract-structures/blob/39b41733c194aaba5695a1a4cbdcd3fcd44a5a66/cards/marked-ray-escape/gilbreath-divisor-plateau-position-lift.md); here the binary input is the **parity of the quotients**, so raw divisible entries may be 8,12,… rather than just 0 or 4. Actual skipped heights on the decoded branch still have to be checked to certify the bridge. A returned source is not an accepted height-6 arrival. All ordinary or scaled parity readouts here are exact for their typed input; the integer order is used only where an explicit phase change or the shallow check requires it.

## Consequence of the new power mismatch bound

The new [unconditional power mismatch preprint](https://github.com/eliottcassidy2000/math/blob/170169272f3a012b04ff6f5be20c6cb0b86/research/gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md), independently derived in [a full Gaussian version](https://github.com/eliottcassidy2000/math/blob/f9fca12cac1bc2f8fff5ce18f7e8f3e9326a8a8f/research/gilbreath_unconditional_anchored_prime_mismatch_gaussian_centering_20261214.md), gives first mismatch O_A(P^A) for any fixed A>1. Applied if one takes that new estimate as established, it excludes the direct **6→3→2** and **6→5→3→2** profiles for all sufficiently late first failures; more generally the 3 phase cannot have bounded entry depth in a sequence of such failures. Previously the power input was used conditionally.

Indeed for the bounded-entry profiles the fixed-depth prime-marker fence forces last black depth s=O(N^θ) at wall depth N for fixed θ>7/12. The global white run requires every dyadic shift P equal to the first power of two above s to match the anchored word until N (inclusive when testing an even failure). Choose A>1 with Aθ<1; the spectral mismatch then happens before N. For the remaining profile through 4, the same mismatch theorem does not itself bound s sublinearly. It gives s≫_ε N^(1−ε) for every fixed ε>0, while the nested parity argument bounds entry to 3 by O(s^θ). Any bounded entry is impossible as above, so this is a genuinely growing depth regime. There is no explicit numerical cutoff or exclusion of that last branch.

## 3. Replay and archival transfers

Through primes below 200,000, scanning local cones of depth at most 35 gives 1,713 actual height-3 arrivals from source 6: 833 direct, 622 through 4 and 258 through 5. All three decoders return the exact same source as the fully integer larger-parent path; 141 through-4 examples reach row three or later before paying the unit. A second replay scans the full triangle until it cools for primes below one million. Among 2,063 interior height-2 cells sourced from 6 that really pass through both 4 and 3, the composite decoder also agrees in every case. This second test uses the outer height-five-style mod-4 relay at the last odd row, which plays the same role as the rightmost terminal collar for actual first failures. The deepest such local witness in that run has depth 16, starting at 362,303. Neither local census proves any infinite wall exclusion.

- [June’s tournament Ising energy](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/01-canon/theorems/THM-559-c3-is-a-line-graph-ising-energy.md) separates observables carried by a projected face from the rest of the exact state. The quotient parity of the height-four phase is a projected observable, not its full integer energy.
- [August’s Stern inverse mod-eight audit](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/01-canon/theorems/THM-4076-stern-inverse-orbit-mod8-and-apex-degree-congruence.md) uses a marked higher bit after an earlier parity read fails. Here the row-three mod-eight marks suffice for the whole divisible height-four phase’s address.
- [August’s cycle-prefix context recurrence](https://github.com/eliottcassidy2000/math/blob/3b4522fc60d47e3cbbd4af39ac89657a834c6d4c/01-canon/theorems/THM-4208-cycle-prefix-arbitrary-context-recurrence-endpoint-energy-and-eventual-positivity.md) preserves the endpoint context before passing to a coarse count. Here the terminal subcone is fixed before the nested decoder is applied, and separate candidate addresses are never glued by treating them as independent.

```js
function sieve(L){const c=new Uint8Array(L+1),p=[];for(let i=2;i<=L;i++)if(!c[i]){if(i>2)p.push(i);if(i*i<=L)for(let j=i*i;j<=L;j+=i)c[j]=1;}return p;}
function find(L){
 const p=sieve(L),g=p.slice(1).map((x,i)=>(x-p[i])/2),n=g.length;
 let a=Uint16Array.from(g),D=new Int32Array(n),next=new Uint16Array(n),nd=new Int32Array(n),m=new Uint8Array(n),nm=new Uint8Array(n);
 for(let i=0;i<n;i++)D[i]=i;
 let out=null,count=0,max=null;
 for(let t=0;t<n;t++){let hot=false;
  for(let i=0;i<n-t;i++){
   if(a[i]>=2){hot=true;if(a[i]===2&&g[D[i]]===6&&m[i]===3){count++;const o={t,i,source:D[i]-i,p:p.slice(i,i+t+2),g:g.slice(i,i+t+1)};if(full(o.g)!==o.source)throw Error(o);if(!out)out=o;max=o;}}
   if(i<n-t-1){const j=i+Number(a[i+1]>a[i]);next[i]=Math.abs(a[i]-a[i+1]);nd[i]=D[j];nm[i]=m[j]|(next[i]===4?1:next[i]===3?2:0);}
  }
  if(!hot)break;[a,next]=[next,a];[D,nd]=[nd,D];[m,nm]=[nm,m];
 }
 return {count,out,max};
}
function rows(a){const R=[a.slice()];while(R.at(-1).length>1){const q=R.at(-1);R.push(q.slice(1).map((x,i)=>Math.abs(x-q[i])))}return R;}
function ancestry(R){let i=0;const path=[];for(let t=R.length-1;t>0;t--){const x=R[t-1][i],y=R[t-1][i+1];path.push([t,R[t][i],i,Math.min(x,y)]);i+=y>x;}path.push([0,R[0][i],i,0]);return path.reverse();}


function reach(w,d,k,t){
 const B=[w.map(x=>x&1)];
 while(B.length<=d)B.push(B.at(-1).slice(1).map((x,i)=>x^B.at(-1)[i]));
 if(B[d][k]!==1)return -1;
 for(let j=d-1;j>=t;j--)k+=B[j][k+1]===1;
 return k;
}
function relay(w,r,c){ // r = -1 means all top gaps divisible by 3.
 const d=w.length-1;if(d<1||r>=d)return -1;
 if(r===-1){const j=reach(w,d,0,1);if(j<0)return -1;
  return j+((w[j]&1)===1);
 }
 const j=reach(w,d,0,r+1);if(j<0)return -1;
 const p=reach(w,r+1,j,r);
 if(c===2){if(p<0||r<1||r>2)return -1;return ancestry(rows(w.slice(p,p+r+1)))[0][2]+p;}
 if(c!==1||r<1||p<0)return -1;
 const i=j+Number(p===j); // Select the even parent (4), not the odd parent (1).
 const b=Math.min(r,3),S=rows(w.slice(i,i+r+1)),z=S[b];
 if(z.some(x=>x%4))return -1;
 const m=reach(z.map(x=>x/4),r-b,0,0);
 if(m<0)return -1;return i+m+ancestry(rows(w.slice(i+m,i+m+b+1)))[0][2];
}
function test(L){
 const z=sieve(L),g=z.slice(1).map((x,i)=>(x-z[i])/2),n=g.length;
 let a=Uint16Array.from(g),o=g.map((_,i)=>i),counts=[0,0,0],nmax=0,t3=0;
 for(let d=0;d<=35;d++){
  for(let i=0;i<n-d;i++)if(a[i]===3&&g[o[i]]===6){
   const w=g.slice(i,i+d+1),R=rows(w);
   const r=R.findIndex(z=>z.every(x=>x%3===0))-1,c=r<0?0:R[r][0]%3;
   if(relay(w,r,c)!==o[i]-i)throw Error([w,r,c,o[i]-i,relay(w,r,c)]);
   counts[c]++;if(c===1){nmax=Math.max(nmax,r);if(r>=3)t3++;}
  }
  const prior=a;const old=o;
  a=prior.slice(1).map((x,i)=>Math.abs(x-prior[i]));
  o=old.slice(1).map((_,i)=>old[i+Number(prior[i+1]>prior[i])]);
 }
 return {counts,nmax,t3};
}


function full(w){
 const R=rows(w),d=R.length-1;
 const e=R.findIndex(row=>row.every(x=>!(x&1)));
 if(e<1)return -1;
 const i=reach(R[e].map(x=>x/2),d-e,0,0);
 if(i<0)return -1;
 const j=i+Number(R[e-1][i+1]%4===3);
 if(R[e-1][j]%4!==3)return -1;
 const x=w.slice(j,j+e),S=rows(x),r=S.findIndex(row=>row.every(y=>y%3===0))-1;
 const k=relay(x,r,r<0?0:S[r][0]%3);return k<0?k:j+k;
}
const a=test(200000),b=find(1000000);
if(a.counts.join()!=="833,622,258"||a.t3!==141||b.count!==2063||b.max.t!==16)
 throw Error([a,b]);
console.log(a,b);
```
