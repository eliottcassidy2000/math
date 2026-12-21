# Residual-two odd near-crown: shores 5,7,9 give clocks 11,none,37

Extend [the near-crown multiplier theorem](https://github.com/eliottcassidy2000/math/blob/b6a9031a911c2cd857bd953f4bb2038f85ebd28b/research/gilbreath-near-crown-general-multiplier-and-paley11.md). Now a=|A| odd, q=a−2, and A^-C=2J+q[0]. The case a=5,q=3 was exactly the Paley11 biplane, with C=A. Here a=7,q=5 and a=9,q=7 are prime multiplicities >2, so the associated prime P fixes centered A,C. Augmentation imposes N≡1 mod a, |C|=(2N+q)/a, and A generates G (since gcd(a,2)=1). The orbit quotient sieve applies with multiplier P in place of2 and the new complementary size. Reproduce it by replacing 2^d−1 by P^d−1, using ord_n(P), and replacing m=(N+a−1)/a by (2N+q)/a in [the general quotient replay](https://github.com/eliottcassidy2000/math/blob/2e0476e30e2ea6b5789231caa4546066175e3b8d/research/gilbreath-odd-shore-crown-classification-11-13-15.md). Here P=5 or7 has no nonzero fixed points unless 3-torsion for P=7; for completeness allow any number of fixed orbits and retain only available orbits from the group type.

For a=7,q=5 the sieve has no surviving rows. Therefore no such odd-abelian clock exists.

For a=9,q=7, the seven surviving rows are:
- C37, [9], Csize9;
- C19², [3,3,3], Csize81;
- C19×C37, [9], Csize157;
- C19³, [3,3,3], Csize1525;
- C19×C1063, [9], Csize4489;
- C25×C1201, [1,8], Csize6673;
- C19×C37×C1063, [9], Csize166065.

## Six exclusions
Any nine-cycle among the groups containing C19 projects to three copies of a nonzero seven-multiplier three-cycle in C19. The integral fiber system A_proj^-Y=2gJ+7[0] on C19 with fiber sizes g=37,1063,39331 is nonsingular modulo1000003, and all three solutions have coordinates outside [0,g]. For C19³, project to isolate one three-cycle (three independent generators); projected A is six zeros plus a three-orbit. With g361, Y(0)=758156 mod1000003>361.

For C19², project killing a three-cycle representative. If two representatives are collinear, isolate the third and reject (zero fiber758080 modulo1000003, capacity19). Otherwise the surviving two projected orbits H and uH must pass the fiber test. Let H={1,7,11}⊂C19. All six uH cosets tested with projected A=3[0]+H+uH, fiber capacity19, leave only uH=−H (representative8). Thus if v,w are basis orbit representatives, the third representative has both coordinates in −H; after scaling within the orbits the only possible shape is A consisting of H multiples of v,w,−v−w. On C19² itself, solve the system on the 121 multiplier-7 orbits modulo1009, with C binary. It is nonsingular, but zero-coordinate721, impossible for a binary set.

For C25×C1201, project to C1201: the eight-cycle has its full eight sites because it must generate that prime factor; fixed site projects to zero. The 151-orbit comparison modulo1009 is nonsingular, zero-coordinate158 exceeds fiber capacity25. Reject.

## The surviving biplane clock
On C37, Csize=9, so C=A. The centered nine-cycle is uniquely scaled to the orbit of1 under7, namely {1,7,12,10,33,9,26,34,16}. Ordered differences occur precisely twice at each nonzero group element, nine at zero. Taking the complement gives the exact-seven external crown, rank-optimal with37 ports. Direct check:
```js
const A=[1,7,12,10,33,9,26,34,16],D=Array(37).fill(0);
for(const x of A)for(const y of A)D[(y-x+37)%37]++;
if(D[0]!==9||D.slice(1).some(x=>x!==2))throw Error('bad');
```
This is the order-seven planar-parameter analogue at residual multiplicity2 (a biplane, not order-eight projective plane). The sequence through nine sites is 5→11,7→none,9→37 for residual2, distinct from 5→21,7→none,9→73 for residual1.

## Reproducible integral projection compiler
Use a product of cyclic groups with coordinates in mixed radix. Construct orbit representatives for multiplier7, and compress the integer convolution onto these orbits. The following exact routine tests whether the unique solution mod a chosen prime can fit the integral fiber bounds (capacity1 for literal membership):
```js
function inv(a,p){let t=0,u=1,b=p;while(a){let q=Math.floor(b/a);[b,a]=[a,b%a];[t,u]=[u,t-q*u]}return ((t%p)+p)%p}
function solve(type,A,g,m){
 let N=type.reduce((a,b)=>a*b,1);
 function coord(x){return type.map(p=>{let a=x%p;x=Math.floor(x/p);return a})}
 function enc(x){return x.reduceRight((s,a,i)=>s*type[i]+a,0)}
 function add(x,y){let b=coord(y);return enc(coord(x).map((a,i)=>(a+b[i])%type[i]))}
 function mul(x){return enc(coord(x).map((a,i)=>7*a%type[i]))}
 let orb=[],idx=new Int32Array(N);idx.fill(-1);
 for(let i=0;i<N;i++)if(idx[i]<0){let o=[],x=i;do{o.push(x);idx[x]=orb.length;x=mul(x)}while(x!==i);orb.push(o)}
 let n=orb.length,H=orb.map((o,i)=>{let row=new Int32Array(n+1);for(let x of A)row[idx[add(o[0],x)]]++;row[n]=2*g+(i===0?7:0);return row});
 for(let k=0;k<n;k++){let i=k;while(i<n&&!H[i][k])i++;if(i===n)throw Error('singular');[H[i],H[k]]=[H[k],H[i]];let R=H[k],u=inv(R[k],m);for(let j=k;j<=n;j++)R[j]=R[j]*u%m;for(let i=k+1;i<n;i++)if(H[i][k]){let row=H[i],v=row[k];row[k]=0;for(let j=k+1;j<=n;j++)row[j]=((row[j]-v*R[j])%m+m)%m}}
 let v=new Int32Array(n);for(let i=n-1;i>=0;i--){let w=H[i][n];for(let j=i+1;j<n;j++)w-=H[i][j]*v[j];v[i]=(w%m+m)%m}return {v,orb};
}
function orbit(p,x){let o=[],y=x;do{o.push(y);y=7*y%p}while(y!==x);return o}
const H=[1,7,11],O=[];let seen=new Set;
for(let x=1;x<19;x++)if(!seen.has(x)){let o=orbit(19,x);o.forEach(y=>seen.add(y));O.push(o)}
for(let o of O)console.log(o[0],solve([19],[0,0,0,...H,...o],19,1000003).v);
for(let g of [19,361])console.log(solve([19],[...Array(6).fill(0),...H],g,1000003).v);
for(let g of [37,1063,39331])console.log(solve([19],[...H,...H,...H],g,1000003).v);
console.log(solve([19,19],[1,7,11,19,133,209,160,360,240],1,1009).v[0]); //721
console.log(solve([1201],[0,...orbit(1201,1)],25,1009).v[0]); //158
```
No general assertion is made for larger residual-two crowns; the compiler is exact for the given finite group rows and preserves the actual projected count lattice.
