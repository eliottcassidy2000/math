# The anonymous Paley histogram keeps the Hamilton-path count mod 4

The [five-vertex Paley histogram collision](https://github.com/eliottcassidy2000/math/blob/41db2bd51e697ba1dab3ddf191df3626e5d7eadb/research/cauchy-paley-anonymous-histogram-first-nonisomorphic-tournaments.md) loses Hamilton counts modulo 8 (11 versus 15), but its agreement modulo 4 is forced. For an induced Paley tournament on a reflection-symmetric support A in F_p, p≡3 mod 4, the number h(A) of directed Hamilton paths obeys
```
h(A) ≡ 3 mod 4   iff p≡3 mod 8, the center belongs to A, and |A|≥3;
h(A) ≡ 1 mod 4   otherwise.
```
In particular the anonymous shift histogram always determines this residue: its mean determines |A|, and the center is present exactly when the size is odd. The result also covers empty and singleton supports (using the usual empty-path convention).

## Derivation

Translate the center to 0 and use nonsquare arcs x→y iff χ(y−x)=−1. The involution α(x)=−x reverses each arc. If no center is in A, mirror-and-reversal pairs every odd directed cycle: the permutation on an odd cycle would otherwise have a fixed vertex. Hence by the [Grinberg–Stanley mod-four theorem](https://arxiv.org/abs/2307.05569), h(A)≡1 mod 4.

If the center is present and at least one antipodal pair is present, apply the [odd-mirror seam formula](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-chan-pak-odd-mirror-full-mod-four.md). For each antipodal pair its contribution is the parity of paths starting at that pair in the owner tournament, multiplied by the indicator that the center-outgoing representative is also the seam-outgoing representative. The center selects x with χ(x)=−1. The seam in that direction requires χ(−2x)=−1; for this x, χ(−2x)=χ(2), because χ(−1)=−1. Thus the two representative choices agree simultaneously for all pairs exactly when χ(2)=−1, equivalently p≡3 mod 8. The sum of all the owner path counts is odd: on every nonempty subset it is the number of Hamilton paths of that induced tournament, odd by Rédei, and the number of nonempty subsets of a nonempty set is odd. The formula follows.

This gives an exact distinction for the Chan–Pak comparison: the anonymous histogram is enough for mod 4 in this centered setting, but not for mod 8, actual path count, or isomorphism. It does not settle which target Hamilton counts occur.

## Exact replay on small supports
```js
function check(p){
 const z=[...Array(p).keys()],Q=new Set(z.map(x=>x*x%p)), k=(p-1)/2;
 for(let q=1;q<1<<(k+1);q++){
  let A=q&1?[0]:[];
  for(let i=1;i<=k;i++)if(q&(1<<i))A.push(i,p-i);
  const m=A.length;if(m>10)continue;
  const end=(1<<m)-1,F=new Uint8Array((end+1)*m);
  const G=A.map(x=>A.reduce((s,y,j)=>s+((+!Q.has((y-x+p)%p))<<j),0));
  for(let i=0;i<m;i++)F[(1<<i)*m+i]=1;
  for(let S=1;S<=end;S++)for(let i=0;i<m;i++)if(F[S*m+i]){
    for(let T=G[i]&~S;T;T&=T-1){
      const j=31-Math.clz32(T&-T), k=(S|(1<<j))*m+j;
      F[k]=(F[k]+F[S*m+i])&3;
    }
  }
  const h=F.slice(end*m).reduce((s,x)=>s+x,0)&3;
  if(h!==(p%8===3&&(q&1)&&m>=3?3:1))throw Error(JSON.stringify({p,A,h}));
 }
}
for(const p of [3,7,11,19,23,31])check(p);
```

Also compare [the anonymous score decoder](https://github.com/eliottcassidy2000/math/blob/6711b9b5910862b6271eaef249301e1d35499909/research/erdos-paley-anonymous-histogram-recovers-tournament-scores.md): the present result needs only size, whereas the distinction at higher precision needs more than even the full unnamed score histogram.
