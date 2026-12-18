# Sharp unrestricted five-rail quadratic wheel cutoff: 953

The largest odd prime p for which **five translates of the square set (including zero)** can cover F_p is **953**. This applies to arbitrary additive centers, with repeats allowed. The [attaining Bolza configuration and trace proof](https://github.com/eliottcassidy2000/math/blob/8bf117122f3c38178bcb9c78dd27fb86ff08ee35/research/heraclitus-gilbreath-five-quadratic-rails-bolza-cover.md) establish the lower bound: use {0,3,373,580,950}. All covers at p=953 are in one orbit under translations and square scalings. The maximum extends the previous 17 and 103 for three and four rails.

The upper bound is computer-assisted with exact binary integer arithmetic. The Frobenius bound in the linked note guarantees a missed residue at p>1339 for p≡1 mod 4 and p>1217 for p≡3 mod 4. It is enough to check the following 45 primes in the intervening ranges. All return no covering set:

    967, 971, 977, 983, 991, 997, 1009, 1013, 1019, 1021, 1031, 1033, 1039, 1049, 1051, 1061, 1063, 1069, 1087, 1091, 1093, 1097, 1103, 1109, 1117
    1123, 1129, 1151, 1153, 1163, 1171, 1181, 1187, 1193, 1201, 1213, 1217, 1229, 1237, 1249, 1277, 1289, 1297, 1301, 1321.

If fewer than five distinct translates were enough at any of these p, one could add distinct translates until there were five, so it suffices to test sets of size five.

## Exact finite certificate

Choose any three of the five centers. Under translations and multiplication by nonzero squares, normalize an ordered pair in the triple to (0,1) when its difference is a square, and otherwise to (0,n), where n is the least nonsquare. In the directed case p≡3 mod 4 one of the two orders of any pair has square difference, so keeping only normalizations with second center 1 loses no orbit. For each triple retain the lexicographically least possible pair (second center, third center) among the admissible normalizations. A cover, if it exists, has a representative with one such retained triple, and both other centers are still completely unrestricted.

After adding a fourth center, compute the set of sites missed by those four. For each missed site x, the set of fifth centers that repair it is x−Q. Test the intersection of those sets by bitsets. A nonempty intersection is both necessary and sufficient; a center already used cannot repair any of the missed sites. If no sites are missed, four suffice and one can append any unused center.

~~~js
const isP=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1};
function cover5(p){
 const q=new Uint8Array(p);for(let i=0;i<p;i++)q[i*i%p]=1;
 let non=1;while(q[non])non++;
 const w=Math.ceil(p/32), hole=Array.from({length:p},()=>new Uint32Array(w)), hits=Array.from({length:p},()=>new Uint32Array(w));
 for(let a=0;a<p;a++)for(let x=0;x<p;x++) {if(q[(x-a+p)%p])hits[x][a>>5]|=1<<(a&31);else hole[a][x>>5]|=1<<(x&31);}
 const bset=p%4===3?[1]:[1,non];
 const inv=new Int16Array(p);for(let a=1;a<p;a++)for(let u=1;u<p;u++)if((a*u)%p===1){inv[a]=u;break;}
 function canon(b,c){const u=[0,b,c];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
   const v=(u[j]-u[i]+p)%p,h=q[v]?1:non,s=h*inv[v]%p;
   if(h>b||h===b&&(u[3-i-j]-u[i]+p)*s%p>=c)continue;
   if(p%4===3&&h===non)continue;
   return false;
 }return true;}
 const hs=new Int16Array(p);
 for(const b of bset)for(let c=1;c<p;c++)if(c!==b&&canon(b,c))for(let d=1;d<p;d++)if(d!==b&&d!==c){
  let k=0;
  for(let j=0;j<w;j++){
   let v=hole[0][j]&hole[b][j]&hole[c][j]&hole[d][j];
   while(v){let z=v&-v;hs[k++]=32*j+31-Math.clz32(z);v^=z;}
  }
  if(!k){for(let f=1;f<p;f++)if(f!==b&&f!==c&&f!==d)return [0,b,c,d,f];}
  for(let j=0;j<w;j++){
   let v=hits[hs[0]][j];
   for(let i=1;v&&i<k;i++)v&=hits[hs[i]][j];
   if(v)return [0,b,c,d,(j<<5)+31-Math.clz32(v&-v)];
  }
 }
 return null;
}
let tested=0;
for(let p=955;p<=1339;p+=2)if(isP(p)&&(p%4===1||p<=1217)){
 if(cover5(p)!==null)throw Error("unexpected cover at "+p);
 tested++;
}
if(tested!==45)throw Error(tested);
console.log(tested,"exact exclusions");
~~~

This gives an exact uniform wheel threshold for any five fixed-offset rails built from a common quadratic whose leading coefficient is nonzero modulo the prime. It is not a bound on actual consecutive-prime runs or a proof of Gilbreath.
