# Rejecting a full cap-six Euler shadow before choosing gap magnitudes

The question left by the [all-shadow cap-six pilot](https://github.com/eliottcassidy2000/abstract-structures/blob/f36b61c2576a2d88d82669f19c9ff683627726b8/concepts/local-update-global-read/gilbreath-cap-six-all-shadow-wheel19-pilot.md) is whether a wheel can reject the entire ordered *parity* shadow before the integer half-gaps are chosen. The answer is yes, but mod 210 is weak: it rejects exactly **20,746 out of 524,288** full Euler parity shadows. Mod 30 rejects none. Surviving mod 210 does not say a shadow has a prime realization, or that any lift stays hot.

For a fixed even wheel Q, maintain the set of possible endpoint residues S in the units modulo Q. A parity p advances S to the union of S+2g for 1≤g≤6 with g≡p mod 2, intersected with the units. This is an exact existential projection: no chosen value has to be retained after its endpoint is known. Empty S certifies rejection of the entire shadow. Thus the wheel runs in parallel with the smaller-bank Euler edge enumerator and can abort a whole parity prefix.

A gap-parity shadow determines its 40 prime residue bits modulo a common complement; fix the first bit to 0. All named edge labels are invariant under that complement. From the first eight bits, the next endpoint bit e determines the appended bit x_i XOR e, and hence the newly exposed gap parity x_(i+7) XOR x_(i+8). The coarse four bits are the Pascal reads in the [32-step Euler replay](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md). Reject as soon as one named label repeats. This enumerates each full parity shadow once. The total 524,288 also follows from 65,536 marked coarse walks times eight physical starts per coarse state with the first bit fixed.

## Exact replay

~~~js
function run(Q, cap) {
 let U=0n, m=(1n<<BigInt(Q))-1n;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let i=0;i<Q;i++)if(gcd(i,Q)===1)U|=1n<<BigInt(i);
 const G=[[],[]];
 for(let k=1;k<=cap;k++)G[k&1].push(BigInt(2*k));
 function advance(x,e){
  let y=0n;
  for(let j of G[e])y|=(x<<j)|(x>>BigInt(Q-Number(j)));
  return y&U&m;
 }
 const C=new Uint8Array(256);
 for(let w=0;w<256;w++)for(let r=1;r<=4;r++)for(let l=8-r,j=l;;j=(j-1)&l){
  C[w]^=((w>>((r+j)&7))&1)<<r;
  if(!j)break;
 }
 let N=0;
 function dfs(w,k,h,P){
  if(k===32){N++;return;}
  for(let e=0;e<2;e++){
   const p=e^((w^(w>>7))&1), code=1<<(C[w]|e);
   if(h&code)continue;
   const S=advance(P,p);
   if(S)dfs((w>>1)|(((w&1)^e)<<7),k+1,h|code,S);
  }
 }
 for(let w=0;w<256;w+=2){
  let P=U;
  for(let j=0;j<7;j++)P=advance(P,((w>>j)^(w>>(j+1)))&1);
  if(P)dfs(w,0,0,P);
 }
 return N;
}
if(run(30,6)!==524288||run(210,6)!==503542)throw Error("shadow census");
~~~

This is a finite reachability calculation for all possible heights in the wheel. It doesn't use prime independence, constrain integer cooling in a surviving shadow, or replace a proof about the prime-2 wall.
