# Mod-64 contextual differences saturate at every module size from seven on

[Euler's independent census](https://github.com/eliottcassidy2000/math/blob/50560fbe85e70bd3b3edb7544ada13ebf80e9190/research/tournament-module-mod64-odd-difference-saturation.md) settles sizes 7–10. An explicit bank settles size 11 below. A finite core construction proves saturation at **every size n≥12**, not just on a list of sizes. There are 1024 attainable differences for odd size and 512 for even size. At size 6, 162 of the 256 generated differences occur. These are actual differences of **one pair** of modules, not generated sums.

Use Q(z), the odd-cycle compression polynomial. The complete fixed-size mod-64 difference coordinates from [the weighted probe theorem](https://github.com/eliottcassidy2000/math/blob/e4ad3dc5596d3c0577c2fcb162b885045b2208fd/research/tournament-module-mod32-two-reads-mod64-new-cycle-bit.md) can be taken as ΔQ(1), ΔQ(2), and ΔB mod 2, where B is its cycle bit. The first is even. By parity of contracted order, Q(2) is divisible by 4 at odd n and by 8 at even n≥6. These upper group sizes are attained by separating the registers.

## A finite calibrator for the first and third coordinates

For n≥12 let c=3 if n≡0,1 mod 4 and c=1 otherwise. For cores on at most six vertices, after padding to n the bit B counts directed cycles of length c mod 4. Contracted order is already above the even-size exception threshold. An ordinal sum multiplies Q(1) and Q(2), and adds B, since all directed cycles remain within one component. Enumerate the cores on at most six vertices and use shortest products in the 64-state group (odd residues mod 64, one bit). For either c, all 64 states are reached using total core order at most 12. Moreover each chosen product has Q(2)=0 mod 64 at each of sizes 12,13,14,15 after transitive padding, verified in the replay. Padding in steps of four preserves the bit and the zero. This gives every (Q(1),B) pair at Q(2)=0 for all n≥12.

## A reservoir for the second coordinate

At odd n≥11, take a six-vertex core A with one marked vertex v, and a transitive tail of odd size t=n−6≥5. Put arcs from v into the tail and from the tail to all other core vertices. Any cycle using the tail must use v, and visits the tail in one increasing run.

Let H,U,V count core Hamilton paths ending at v, summed over respectively zero, one or two omitted unmarked core vertices. Write J for the sum over odd cycles in the core avoiding v of the number of Hamilton paths in the complementary core ending at v; count cycles with their multiplicities. Let K be the analogous sum after additionally omitting one vertex outside that cycle and not v. Then the numbers of spanning cycles and cycles of length n−2 are H and H·binom(t,2)+Ut+V. The number of disjoint odd-cycle pairs covering n−1 vertices is Jt+K: the missing point lies in the tail in the first term and in the core in the second. There must be a tail-using cycle in all these counts since the core is too small.

Only contracted orders 1 and 3 contribute to Q(2) mod 64. Thus

    Q(2)/4 ≡ H + 4(H·binom(t,2)+Ut+V) + 8(Jt+K) (mod 16).

The finite core table below hits all 16 residues, in order, for each odd t mod 8. For even n≥12 use the odd reservoir of size n−1 padded by one vertex, doubling Q(2). Pick any such reservoir for the required second difference; subtract the calibrator matching the desired first and third differences. This realizes all three coordinates in the same pair.

## Exact replay

Use `canon` and the subset path recurrence from [the mod-32 census](https://github.com/eliottcassidy2000/math/blob/b60fb17be9d85b9f4f8e7cd9c56ed1eb9abfa673/research/tournament-module-mod32-single-pair-saturation-all-sizes.md); change the modulus in `f` to 64. Equivalently the following verifier uses that canonicalizer plus an independent path/cycle recurrence with BigInt edge masks.

```js
function core(n,w){
 const N=1<<n,E=Array(n).fill(0),P=Array.from({length:N},()=>Array(n).fill(0)),C=new Uint32Array(N);
 let b=0n;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,b++)
  if(BigInt(w)>>b&1n)E[i]|=1<<j;else E[j]|=1<<i;
 for(let r=0;r<n;r++){
  P[1<<r][r]=1;
  function walk(v,S,l){
   if(l>=3&&(l&1)&&(E[v]>>r&1))C[S]++;
   for(let j=r+1;j<n;j++)if(!(S>>j&1)&&(E[v]>>j&1))walk(j,S|1<<j,l+1);
  }
  walk(r,1<<r,1);
 }
 for(let S=1;S<N;S++)for(let v=0;v<n;v++)if(P[S][v])
  for(let j=0;j<n;j++)if(!(S>>j&1)&&(E[v]>>j&1))P[S|1<<j][j]+=P[S][v];
 const H=P.map(row=>row.reduce((a,b)=>a+b,0)), F=N-1;
 let q=0;for(let S=1;S<F;S+=2)q+=H[S]*H[F^S];
 return {P,C,F,h:H[F]&63,q:(2*(H[F]+q))&63};
}
const pc=x=>x.toString(2).split("1").length-1;
const cores=[];for(let n=1;n<=6;n++)for(const m of canon(n))cores.push({n,m,...core(n,m)});
const len=L=>L.reduce((a,x)=>a+x.n,0);
for(const c of [1,3]){
 const G=new Map();
 for(const T of cores){
  let b=0;for(let A=1;A<=T.F;A++)if(pc(A)%4===c)b^=T.C[A]&1;
  let k=T.h*2+b;if(!G.has(k))G.set(k,T);
 }
 const D=new Map([[2,[]]]);
 for(let pass=0;pass<12;pass++)for(const [a,L] of [...D])for(const [b,T] of G){
  const k=(((a>>1)*(b>>1)&63)<<1)+((a^b)&1), W=[...L,T];
  if(!D.has(k)||len(W)<len(D.get(k)))D.set(k,W);
 }
 if(D.size!==64||[...D.values()].some(L=>len(L)>12))throw Error("calibrator");
 for(let n=12;n<=15;n++)if((n%4<=1?3:1)===c)
  for(const L of D.values())if(L.reduce((z,T)=>z*T.q%64,2**(n-len(L))%64))
   throw Error("second register not zero");
}
const R=[[[0,3],[9,1],[4,1],[10,1],[0,1],[4,2],[73,2],[20,3],[2,3],[4,0],[8,2],[22,1],[8,1],[0,0],[12,3],[5,1]],[[0,3],[0,0],[18,3],[20,3],[0,2],[4,3],[147,5],[10,1],[2,3],[2,0],[4,1],[5,1],[0,1],[4,0],[12,3],[26,3]],[[0,3],[4,0],[4,1],[22,1],[0,1],[0,0],[73,2],[5,1],[2,3],[9,1],[8,2],[10,1],[8,1],[4,2],[12,3],[20,3]],[[0,3],[2,0],[18,3],[5,1],[0,2],[4,0],[147,5],[26,3],[2,3],[0,0],[4,1],[20,3],[0,1],[4,3],[12,3],[10,1]]];
for(const [j,L] of R.entries())for(const [r,[m,v]] of L.entries()){
 const t=2*j+1,{P,C,F}=core(6,m);let U=0,V=0,J=0,K=0,H=P[F][v];
 for(let i=0;i<6;i++)if(i!==v){
  U+=P[F^1<<i][v];for(let k=i+1;k<6;k++)if(k!==v)V+=P[F^1<<i^1<<k][v];
 }
 for(let A=1;A<=F;A++)if(!(A>>v&1)&&C[A]){
  J+=C[A]*P[F^A][v];for(let i=0;i<6;i++)if(i!==v&&!(A>>i&1))K+=C[A]*P[F^A^1<<i][v];
 }
 if(((H+4*(H*t*(t-1)/2+U*t+V)+8*(J*t+K))&15)!==r)
  throw Error("second-register reservoir");
}
const W=["10309121465414532","1191934109784396","6944526967487438","14823416373967446","13729715741532819","17604728090062945","13976242770878908","969720233297002","6317968601837089","12880607309468227","27908705980522989","6299504525619747","5235602873992565","11652747077183625","9693542436735947","3423538101900685","33468368807674370","35836920533777909","29265064875091742","1950350961363819","24835371257336597","3053277135207290","27611248028140061","3310348020477840","4745227691808502","12898235375105560","2127112018670514","25504046422574874","6119909268032044","26414749480760764","23089568864569891","29914111111884487","25398199337887698","22319483951525187","12628129864701618","15966800037979295","19590332654678427","1989249294659366","6239445018780413","18456858215582188","7362591016831154","7457912062007469","1295066543379460","13874770993325519","23157369645921904","944349050999822","23289801520144037","26309597173960377","6978653776745264","1027135155185327","5983004216651088","23098436215534000","19974364658217758","12406644642319437","12242962775036019","34580940776089473","10305601727041951","1833397511062051","3038577121163085","2462010978072121","7972119193449470","4974952498931890","1768723765917676","16973646159124889","33679472671869058","20589868822585058","33104503065884481","34261949493057667","25541136767403378","11613161579843630","27398849694151642","5523692747300689","1621652888674446","23369530653140536","15780095669385387","34985579927520958","8970908874964830","30829678826991949","11833749886103781"];
const P11=W.map(w=>{const x=core(11,BigInt(w));let b=0;
 for(let A=1;A<=x.F;A++)if(pc(A)%4===1)b^=x.C[A]&1;
 return [x.h,x.q,b];
});
const D11=new Set;
for(const a of P11)for(const b of P11)D11.add([a[0]-b[0]&63,a[1]-b[1]&63,a[2]^b[2]].join());
if(D11.size!==1024)throw Error("eleven order");
```

The construction concerns tournament modules and contextual Hamilton counts. It is not a statement about Rule 30 evolution or a proof of Chan–Pak.
