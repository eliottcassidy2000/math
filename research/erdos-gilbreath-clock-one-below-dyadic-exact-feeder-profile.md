# Just below a dyadic width, the binary feeder has an exact sparse profile

**Proved for the synthetic matched clock.** The [one-above-dyadic half-density law](https://github.com/eliottcassidy2000/math/blob/bb311a51b83668a7672c8658bb075c8b976e7bef/research/heraclitus-gilbreath-nondyadic-matched-clock-binary-feeder-period.md) and [phase-delay estimate](https://github.com/eliottcassidy2000/abstract-structures/blob/af9d37c4dad25a095b7efcdf758af33c9317ad84/abstract-concepts/gilbreath-nondyadic-feeder-sharp-phase-delay.md) leave a complementary family on the other side. Let P=2^r≥4, q=P−1, and pulse the boundary b at t≡a mod q. The width-q strip has its first q−1 cells binary and final entrance height H≥2. Over the exact period **Pq**, the minimum binary feeder pulse count is **4q−6**, not half the period (except q=3). Every prefix minimum, at every phase a, uses just two parity repairs on the P residue lanes.

## Two odd lane banks

For D=1+backward shift over F₂, the binary feeder satisfies D^(q−1)x=b. Take the reference word y=Db, which has two adjacent ones per q-cycle. The index q=P−1 has all its binary digits 1. Therefore
```
D^(q−1)y = D^q b = sum_{i=0}^q b(t−i) = 1+b(t).
```
So x=y+z with D^(P−2)z=1. Applying D² makes z P-periodic. Conversely D^(P−2) sums precisely the even shifts 0,2,…,P−2, so the exact condition on each P-period is that the number of marks is **odd on both the even and the odd lanes**. This parametrizes all 2^(P−2) binary entrance phases, either by the triangular inverse from one feeder's q−1 consecutive outputs or by matching the dimension of the homogeneous recurrence.

Because P≡1 mod q, each P-lane visits every q-residue once during Pq steps. The reference y has two pulses per lane. Complementing a lane increases its pulse count by q−4. For q≥7 the minimum complements one even and one odd lane and no others, giving 2P+2(q−4)=4q−6. For q=3, each bank has two lanes, and odd parity again forces one complement each. More generally the full-period weight distribution is the law of 2P+(q−4)K, where K is the sum of two odd-subset sizes of P/2 lanes each; particular launch phases count separately. In contrast to the half-density family, the minimum density here is asymptotic to 4/q, not a positive constant.

## Exact prefix profile with the address attached

For t≤T and a fixed lane r modulo P, let N_r count its visits and U_r count the visits at the two q-residues a,a+1. Complementing that lane costs N_r−2U_r in the pulse total. Independently in the two lane banks, take every negative-cost complement; if the number taken is even, flip the lane of smallest absolute cost. Add the selected costs to the reference total sum U_r. This solves the exact minimum over feeder phases, because correction of a wrong parity needs at least one toggled lane and the least absolute cost suffices. The formula costs O(P) per deadline by CRT: in lane r, times r+Pj meet the two marked residues at j≡a−r,a+1−r mod q. This works for arbitrary deadlines, including beyond one period.

The later of the (H−1)st feeder pulses is exactly the first deadline whose phase minimum reaches H−1. For the aligned clock and H=17, widths 7,15,31,63,127 give **46,94,190,382,766** respectively. The width-15 *whole strip* can still need 240 pushes: its first slot can retain the tall launch. Neither model assures any prime continuation. The [marked staircase reflection](https://github.com/eliottcassidy2000/math/blob/51cba80533a4a510301075293eaadb7d3d40e89e/01-canon/theorems/THM-316-staircase-antipalindrome.md) suggests keeping the labeled lanes here; knowing just P or the total number of complements cannot price an initial deadline.

```js
function profile(q,T,a=q){
 const P=q+1,W=[0,0],flip=[0,0],pen=[Infinity,Infinity];let base=0;
 for(let r=1;r<=P;r++){
  const N=T<r?0:1+Math.floor((T-r)/P),j=((a-r)%q+q)%q;
  const U=[j,(j+1)%q].reduce((s,b)=>s+(N<=b?0:1+Math.floor((N-1-b)/q)),0);
  const d=N-2*U,k=r&1;base+=U;
  if(d<0){W[k]+=d;flip[k]^=1;}
  pen[k]=Math.min(pen[k],Math.abs(d));
 }
 return base+W[0]+W[1]+(flip[0]?0:pen[0])+(flip[1]?0:pen[1]);
}
for(const q of [3,7,15])for(let a=1;a<=q;a++){
 const P=q+1,L=P*q,M=Array(L+1).fill(Infinity), mask=(1<<(q-1))-1;
 for(let z=0;z<=mask;z++){
  let y=z,o=0;M[0]=0;
  for(let t=1;t<=L;t++){
   for(let i=1;i<q-1;i*=2)y^=y<<i;
   y&=mask;if((t-a)%q===0)y^=mask;
   o+=(y>>(q-2))&1;M[t]=Math.min(M[t],o);
  }
 }
 for(let t=0;t<=L;t++)if(M[t]!==profile(q,t,a))throw Error([q,a,t]);
 if(M[L]!==4*q-6)throw Error('period');
}
for(const [q,t] of [[7,46],[15,94],[31,190],[63,382],[127,766]])
 if(profile(q,t)!==16||profile(q,t-1)!==15)throw Error('cutoff');
```
