# Actual double-square chords with shared ordinary fresh joins: sharp 71 and 75

On the marked coarse branch-12 progression of the [first-thirteen experiment](https://github.com/eliottcassidy2000/math/blob/146ded5547f82be7a204455fbf3ceac952186b08/research/fermat-collatz-first-thirteen-sharp-65-shared-cylinder-two-chords.md), the first compatible shared-join cap is **71 for landings 5/13** and **75 for landings 12/13**. Both yield infinitely many actual positive integer seeds with the two square chords and corresponding smaller ordinary fresh rivals, by the [surjective ternary seed register on the genuine Pell rays](https://github.com/eliottcassidy2000/math/blob/f32bdc1b020d67c7ee485b4d673b016abae0e13a/research/collatz-landing13-two-double-square-rays-surjective-ternary-seed.md). These are not claims that either smaller rival is square or that every exhibited seed follows an additionally prescribed depth-64 continuation.

At 71 the first pair has two intersecting cylinders, with `v=693064755647` or `7208444259323 mod 3^28`. Their lengths (5,13) are respectively (71,65) and (71,70). The second pair at 75 has four cylinders, `v=486557943308,1525968851543,1533077019260,2223648235511 mod 3^26`, each of lengths (75,70). The previous [global chord compatibility screen](https://github.com/eliottcassidy2000/abstract-structures/blob/283a3bff00966899814991b87300f22fbb654689/research/collatz-first-thirteen-global-double-square-chord-pair-classification.md) rules out all other landing pairs and all branch-14 pairs, without an inverse-length cap.

For the lower bounds, make a ternary prefix tree of the landing-13 first-hit cylinders. During the other two inverse walks, an even inverse or an already-legal odd inverse does not change the precision. Every newly imposed ternary digit advances in the tree. A missing branch certifies disjointness, and reaching a terminal leaf makes every deeper prefix eligible. Prune only on disjointness, the exact predecessor rules, or the original relaxed height bound. This implements the landing-13-first streaming idea from the preceding [through-68 exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/4e16026197e1a23f914b6f2251b3ca69d511fd9e/research/collatz-first-thirteen-double-square-shared-joins-excluded-through-68.md). At caps 70,71 there are 2,808 maximal landing-13 classes; at caps 74,75 there are 23,039. Comparison keeps both marks on the same seed: the archive's [joint-square conic card](https://github.com/eliottcassidy2000/abstract-structures/blob/ad3f0c55ae9628cbc030bdc17924158ca929024a/abstract-concepts/landing-cylinder-overlap-and-joint-square-conic.md) distinguishes that test from separate local solvability.

Each listed word is checked by direct affine replay on the base seed of its cylinder and the next seed. Integer differences at every division guarantee integrality throughout that cylinder. Both endpoints are positive and smaller than the seed, have positive slopes below the seed slope, and the first inverse has the opposite incoming type from the original edge. Since every listed ternary address is realized on the correct positive Pell ray, this converts the address list to actual infinitely many integer examples, without treating the first representative of a congruence class as a Pell witness.

```js

function census(R,r0,keep,bank=null){
const X0=1019n+512n*3n**14n*BigInt(r0),S0=8192n*3n**14n,L=27584393904123n;
const P=[1n],Q=[1n];for(let i=0;i<R;i++){P.push(3n*P.at(-1));Q.push(2n*Q.at(-1));}
const mod=(a,m)=>(a%m+m)%m;
const out=[];let y0=X0,a0=S0;
for(let j=1;j<=13;j++){
 const odd=y0%2n===1n;
 if(a0%2n)throw Error("forward");
 y0=odd?(3n*y0+1n)/2n:y0/2n;a0=odd?3n*a0/2n:a0/2n;
 if(!keep.includes(j))continue;
 const hits=[];let n=0;
 function visit(y,a,r,M,d,w,tr){
if(tr&&!tr.hit&&!tr.some(Boolean))return;
 n++;const X=X0+S0*r,S=S0*M,h=X>=L?0n:(L-X+S-1n)/S;
 const Y=y+a*h,xx=X+S*h;
 if(d&&(a<S||Y<xx)){
 if(!(a<=S&&Y<xx))throw Error("height exception");
 hits.push([r,M,d,w,y,a]);return;
 }
 if(d===R)return;
 const l=R-d;
 if(a*Q[l]>=S*P[l]&&(Y+1n)*Q[l]>=(xx+1n)*P[l])return;
 if(d||odd)visit(2n*y,2n*a,r,M,d+1,w+"0",tr);
 if(!d&&odd)return;
 if(a%3n===0n){if(mod(y,3n)===2n)visit((2n*y-1n)/3n,2n*a/3n,r,M,d+1,w+"1",tr);}
 else {let i=0n;while(mod(y+a*i,3n)!==2n)i++;visit((2n*(y+a*i)-1n)/3n,2n*a,r+M*i,3n*M,d+1,w+"1",tr?.hit?tr:tr?tr[Number(i)]??[]:null);}
 }
 visit(y0,a0,0n,1n,0,"",bank);
 out.push({j,n,hits,X0,S0,y0,a0});
}
return out; }
function canon(A){const seen=new Map;for(const q of [...A].sort((a,b)=>a[1]<b[1]?-1:a[1]>b[1]?1:0)){let m=q[1],k=q[0];for(;m>1n;m/=3n)if(seen.has(k%m+":"+m))break;if(m===1n)seen.set(q[0]+":"+q[1],q);}return [...seen.values()];}
function join(A,B){let out=[];for(const [src,dst,swap] of [[A,B,0],[B,A,1]]){const M=new Map(src.map(q=>[q[0]+":"+q[1],q]));for(const y of dst)for(let m=swap?y[1]/3n:y[1];m>=1n;m/=3n){const x=M.get(y[0]%m+":"+m);if(x)out.push(swap?[y,x,y]:[x,y,y]);}}return out;}

function trie(rows){let R=[];for(const [r,m] of rows){let z=R;for(let p=1n;p<m;p*=3n){const d=Number(r/p%3n);z=z[d]??(z[d]=[]);}z.hit=true;}return R;}
function paired(R){const a=census(R,12,[13])[0],A=canon(a.hits),tr=trie(A);const b=census(R,12,[5,12],tr);
return {R,A:A.length,n:a.n,others:b.map(z=>[z.j,z.n,join(canon(z.hits),A).map(h=>h.map(q=>[String(q[0]),String(q[1]),q[2],q[3]]))])};}

const a=paired(70),b=paired(71),c=paired(74),d=paired(75);
if(a.others[0][2].length||b.others[0][2].length!==2||
 c.others[1][2].length||d.others[1][2].length!==4||
 [a.A,b.A,c.A,d.A].join()!=='2808,2808,23039,23039')throw Error('cutoffs');
const W=[[5,"693064755647","22876792454961",71,65,"00000010010110010100010111101111111110011001101111111011110101111111111","00001000111101001001101111010000111110101010111111111111101111111"],[5,"7208444259323","22876792454961",71,70,"00000010010110010100010111101111111110011001101111111011111101101111111","0000100011110100100110111101000011111010101011111111111110111110101111"],[12,"1525968851543","2541865828329",75,70,"000000101110010101011101100100110111110011011011110001110111101111111111111","0000100011110100100110111101000011111010101011111111111111001101111111"],[12,"2223648235511","2541865828329",75,70,"000000101110010101011101100100110111110011011011110111110110110110111111111","0000100011110100100110111101000011111010101011111111010111111111110111"],[12,"486557943308","2541865828329",75,70,"001001000110101001101101010101011001110110111101111000111011110111111111111","0000100011110100100110111101000011111010101011111111111111100110111111"],[12,"1533077019260","2541865828329",75,70,"001001000110101001101101010101011001110110111101111011111011011011011111111","0000100011110100100110111101000011111010101011111111101011111111111011"]];
const actual=[b.others[0],d.others[1]].flatMap(([j,n,B])=>B.map(([x,y,w])=>[j,w[0],w[1],x[2],y[2],x[3],y[3]]));
if(JSON.stringify(actual)!==JSON.stringify(W))throw Error('addresses');
for(const [j,r,m,l,k,w,t] of W){
 const B=[BigInt(r),BigInt(r)+BigInt(m)].map(v=>{
 const x=1019n+512n*3n**14n*(12n+16n*v),Y=[x];
 for(let i=0;i<13;i++){const y=Y.at(-1);Y.push(y%2n?(3n*y+1n)/2n:y/2n);}
 const check=(j,w,l)=>{let y=Y[j];if(w.length!==l)throw Error('length');
 for(let i=0;i<w.length;i++){if(w[i]==='1'){if(y%3n!==2n)throw Error('noninteger');y=(2n*y-1n)/3n;}else y*=2n;
 if(i===0&&y===Y[j-1])throw Error('not fresh');}
 if(y<=0||y>=x)throw Error('height');return y;};
 return [x,check(j,w,l),check(13,t,k)];});
 for(let i=1;i<=2;i++)if(B[1][i]-B[0][i]>=B[1][0]-B[0][0])throw Error('slope');
}
```
