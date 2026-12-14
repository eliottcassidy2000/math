# Exactly 48 signed-difference keys can support a capped five-prime collision

This gives a complete algebraic filter for the [five-prime cap-two collision search](https://github.com/eliottcassidy2000/math/commit/4d9b19e6e942f69c69c9c9091655beb768c294bc), not a search cutoff and not a new prime existence theorem. It handles every gap shape at once.

Let the ordered prime residues be given modulo 2m with 4|m and m≥8. For a tuple of odd primes these determine the four raw half-gap residues a,b,c,d modulo m. Write
```
 x=b−a, y=c−b, z=d−c mod m.
```
The penultimate pair is (||x_lift|−|y_lift||, ||y_lift|−|z_lift||), where the lifted steps are signed integers. A key is called eligible if positive integer lifts of its half-gap word exist with both apices 0 and 2 while **both** penultimate pairs lie in {0,2}². At this formal stage no primality or consecutive-primality constraint is imposed.

**Exact criterion.** It is necessary and sufficient that 2y≡±2 mod m and that, among the endpoint steps x,z, at least one belongs to
```
 A={y,−y},
```
while the other belongs to
```
 S={±y, ±(y−2), ±(y+2)}.
```
There are exactly **48** eligible triples (x,y,z) modulo m, of which 16 are ambiguous on both ends and 32 on one end. Thus among the m³ unrestricted signed-difference triples the eligible fraction is 48/m³. Including the initial odd prime residue and one initial half-gap residue gives 48m² ordered odd-residue keys out of m⁵. These fractions are combinatorial; there is no assumption that prime keys occur uniformly.

**Proof.** Let H be the magnitude of the middle lifted step. Its residue is y or −y. For an endpoint step r, a zero in the penultimate row is possible exactly if r≡±H. A two is possible exactly if r≡±(H−2) or ±(H+2). Both tests are unchanged upon replacing H's residue by its negative. They are simultaneously sufficient: choose H arbitrarily large in the selected residue class, then choose each endpoint magnitude as H or H±2 and choose signs to match the given step residues. The steps can be integrated to positive integer half-gaps by adding a sufficiently large common level of the correct initial residue. They then determine an ordered odd-integer tuple of the correct starting residue.

The two penultimate coordinates can therefore be chosen independently. The apex is 2 iff exactly one of them equals 2. It can vary iff one end permits both 0 and 2 and the other permits at least one. The ambiguous end has r≡±H and r≡±(H±2). Equality with the same sign is impossible, since m≥8. Equality with opposite signs is equivalent to 2y≡±2 mod m. The congruences give four possible y, all odd because m/2 is even. For each, A has size 2 and S size 4: exactly one offset H±2 is congruent to −H, and the other contributes a distinct two-element sign class. Hence there are 2·4+4·2−2·2=12 endpoint pairs per y; four are ambiguous at both ends.

**The one-mark mechanism is forced, and sufficient formally.** Choose a single ambiguous end, leave the middle step and the opposite step fixed, and change that end's magnitude from H to the H±2 option in the same signed residue class. It must reverse sign. One can change the corresponding outermost raw half-gap alone by a multiple of m and keep positivity by a common translation. All three signed steps are odd, so after the first differences every comparison has equal-parity inputs and supplies no odd mod-4 orientation correction. The flipped first comparison is one of the two endpoint signs; its Pascal coefficient in the apex is one. This construction makes the original screened pair have exactly one changed live odd sign. It does not imply that every literal prime pair with that key changes only one sign.

A scan may reject the other keys before it stores a pair; after this rejection all 48 formal step patterns still need an actual prime test. The archived unconditional mod-32 and mod-64 pairs pass the filter. The condition by itself does not imply any surviving residue class contains two actual consecutive-prime windows, and in particular says nothing about the prime-3 apex.

## Exact residue replay

19,392 feasible capped-triple residue keys are tested at ten moduli, including m=128 and 256. The three signed magnitudes are independently enumerated, rather than imposing the criterion on the construction.
```js
const mod=(x,m)=>(x%m+m)%m;
let checked=0;
for(let m of [8,12,16,20,24,28,32,64,128,256]){
 const pattern=new Map(),mask=new Map();
 for(let j=0;j<m;j++)for(const a of [-2,0,2])for(const c of [-2,0,2])
 for(const si of [-1,1])for(const sj of [-1,1])for(const sk of [-1,1]){
   const x=mod(si*(j+a),m),y=mod(sj*j,m),z=mod(sk*(j+c),m),i=(x*m+y)*m+z;
   const b=1<<Number((a===0)!==(c===0));mask.set(i,(mask.get(i)||0)|b);
 }
 for(const [i,b] of mask){
  const z=i%m,y=Math.floor(i/m)%m,x=Math.floor(i/m/m);
  const special=mod(2*y,m)===2||mod(2*y,m)===m-2;
  const A=v=>v===y||v===mod(-y,m);
  const S=v=>[-2,0,2].some(d=>[1,-1].some(e=>v===mod(e*(y+d),m)));
  if((b===3)!==(special&&((A(x)&&S(z))||(A(z)&&S(x)))))throw Error([m,x,y,z,b]);
  if(b===3)pattern.set(i,b);checked++;
 }
 if(pattern.size!==48)throw Error([m,pattern.size]);
}
console.log(checked);
```
