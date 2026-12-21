# A closed span-two surgery formula and a three-width law

This specializes the [short-reversal two-apex repair](https://github.com/eliottcassidy2000/math/blob/6ba586793fd603613dc24c025e57047317629d5c/research/erdos-chan-pak-strong-short-reversal-two-apex-gap-repair.md) to the reversal that creates one directed triangle among three consecutive spine vertices. It gives an explicit scalar formula (no path-state matrix), and reduces the *all-order strongly connected* span-two subfamily in the [one-apex endpoint gap](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md) to exactly three possible spine widths. In particular the terminal-triangle repair is one boundary of the same expression.

Start with a transitive spine word A u v w B, using bit 1 when the apex beats the vertex. Reverse the chain arc from the u vertex to the w vertex. Let h(C)=1+2Q(C) be the original one-apex count on a subword C, including h(empty)=1. Define a to be the binary value of A (leftmost bit most significant) and b the binary value of the complemented B read from right to left. Put α=1 if A is empty or ends in 0, and β=1 if B is empty or starts in 1. Then the switched count is h(AuvwB)+Δ with

    Δ = 4ab + 2(h(A)+h(B)−α−β)
        +(2−u−v)(a+β) + (v+w)(b+α)
        +(w−u)(a+b+1).

Prefix and suffix values and their Q's give every span-two arc response of one word in O(m) arithmetic. To update prefix Q when appending a zero, add ceil(previous binary-prefix-value/2); appending a one adds nothing. Converse gives the reversed-complement suffix update.

## Why the local formula is exact

Split the Hamilton path before and after the apex. Exterior spine vertices in each part are in their increasing order and the triangle vertices in each part form one contiguous run. The a choices of A assignments are exactly those with a nonempty after-part whose first vertex accepts the arc from the apex. Analogously b counts B assignments with a nonempty before-part whose last vertex can enter the apex.

If all three marked vertices lie before the apex and B's before-part is nonempty and valid, their local order count increases by 2. When B's before-part is empty, the local last mark must be zero; the increase is the number of zeros among the three marks minus the original last-zero indicator, namely 2−u−v. If A's after-part is nonempty valid use a choices independently; if it is empty and B's before-part is nonempty, precisely h(B)−β assignments are valid; if both are empty in these senses, use β. The combined count increase for this case is 2(ab+h(B)−β)+(2−u−v)(a+β). The all-three-after case by converse is 2(ab+h(A)−α)+(v+w)(b+α).

In a split of the triangle only the partition that puts the reversed pair together can change its internal order. When the pair is before the apex and no B vertex is before, the local last mark changes from w to u, giving an increase w−u, times a+v choices for the part after. When the pair is after and no A vertex is after, the first mark changes from u to w, giving the same increase times b+1−v choices. Adding yields Δ. No other assignment changes its local order or boundary tests.

## Sharp width restriction for the gap (three sufficient widths)

Let N=2^r, r≥5, and take the open interval 2N²+3N+1 < H < 2N²+9N/2+1. Write m for the spine size. Then a strongly connected realization of this form necessarily has

    m ∈ {2r+1, 2r+2, 2r+3}.

For the lower bound on m, set U=2^|A|, V=2^|B|, so UV=2^(m−3). Use a≤U−1, b≤V−1, h(A)≤U and h(B)≤V. In Δ the coefficients of a and b outside 4ab are at most 3 and the leftover constant after collecting 2h(A)+2h(B) is at most 1. Hence Δ≤4UV+U+V−1≤5·2^(m−3). Since h<2^m, this excludes m≤2r.

If the triangle is strictly interior in a strong tournament, the very first and last bits must be 1 and 0 (otherwise the vertex is a source or sink). Consequently a,b≥1. In Δ all terms outside (w−u)(a+b+1) are nonnegative, and 4ab≥a+b+1, so Δ≥0. The forced endpoint inversion then gives H≥1+2^(m−2). This excludes all m≥2r+4.

When the triangle is at the left end, the final spine bit must still be 0 (if B is nonempty), and at least one triangle mark must be 1. Here b≥2^(m−4) and the closed formula reduces to

    Δ = 2h(B)−(u+v)β+(v+2w−u)(b+1).

The first two terms sum to a nonnegative number. If u=0 and v=1, the base count is ≥1+2^(m−3) from the final bit, and Δ≥b+1. If u=v=0 then w=1, the base count is ≥1+2^(m−4) and Δ≥2(b+1). If u=1 and v+w>0, Δ≥0 and the forced first/last pair gives base count ≥1+2^(m−2). Finally if (u,v,w)=(1,0,0), direct substitution in h gives h=h(B)+4+4b, so H=3h(B)+3b+3−β≥3·2^(m−4)+5. In all four cases H>3·2^(m−4), excluding m≥2r+4. The terminal case follows by converse.

## Checks and witness

Independent subset DP verified the scalar formula for all 6,152 combinations of words of lengths 3,…,9 and named span-two positions. The span-two family includes a strongly connected tournament with H=131,999, in the gap at N=256, excluded by the complete one-apex chart. Use spine width 17, little-endian integer word 99, reverse the arc from index 1 to 3 (zero-based). The first and final bits are 1 and 0, and the increasing spine path still exists, so it closes through the apex to show strongness. This target is coprime to 3, unlike an unmarked cyclic triangle module. The formula and necessary width bound do not assert complete coverage by span-two or by unrestricted tournaments.

## Complete strong marked-triangle census through r=10

Unlike the centered sweep, this enumerates all positions of the one span-two reversal and all three necessary widths. Restrict the three local marks to one or two ones (the all-equal module is omitted). For interior positions strongness is exactly that the first spine bit is 1 and the last is 0. At the left boundary the first triangle is strongly connected, so it is enough that the apex beats at least one triangle vertex and the final spine bit is 0. The terminal case is the converse. These are the filters in the replay.

| r | Missing from one-apex | Repaired by this bank | Also missing from the terminal-triangle bank |
|---:|---:|---:|---:|
| 5 | 12 | 12 | 4 |
| 6 | 21 | 17 | 9 |
| 7 | 47 | 40 | 19 |
| 8 | 98 | 82 | 42 |
| 9 | 206 | 176 | 76 |
| 10 | 396 | 345 | 202 |

At r=10, the two triangle banks together with one apex leave 51 targets, before adding any larger terminal tournaments. The 202 repairs missed by both comparison banks use internal surgery, not just an end triangle. The strong span-two bank alone leaves 51 one-apex misses; its overlap with the strong terminal-triangle repairs is exactly 143, since that terminal family is a subfamily of this marked-triangle bank, so the union adds nothing to span two at this scale. The first prime-count witness in this span-two scan is 2,100,821 (spine width 21, little-endian word 429, reverse zero-based arc 2→4).

```js
const solve=(r,mlo,mhi)=>{
const N=2**r,L=3*N/2,U=9*N/4,K=U-L-1,one=new Uint8Array(K),newer=new Uint8Array(K),wit={},counts=[];
const M=N/2,rev=new Int32Array(M),J=new Int32Array(M);
for(let x=1;x<M;x++){let u=x>>1;rev[x]=rev[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2);}
for(let y=0;y<M;y++)for(let z=0;z<2;z++){const f=x=>N*(x-y)-rev[x]+rev[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2));let a=0,b=M;while(a<b){let h=(a+b)>>1;if(f(h)<=L)a=h+1;else b=h;}for(let x=a;x<M;x++){let v=f(x);if(v>=U)break;one[v-L-1]=1;}}
const terminal=new Uint8Array(K);
for(let n=2*r-2;n<=2*r;n++)for(let B=2**(n-1);B<2**n;B++){
 let pre=0,q0=0;for(let i=n-1;i>=0;i--){let b=B>>i&1;if(!b)q0+=(pre+1)>>>1;pre=2*pre+b;}
 for(let t=1;t<=2;t++){let q=(4+6*q0+t*(3*B+(B&1)))/2-N*N;if(q>L&&q<U)terminal[q-L-1]=1;}
}
let beyond=0;for(let m=mlo;m<=mhi;m++){let raw=0,newCount=0;
const AP=new Float64Array(m+1),QP=new Float64Array(m+1),BP=new Float64Array(m+1),RP=new Float64Array(m+1);
for(let word=0;word<2**m;word++){
 for(let i=0;i<m;i++){let b=word>>i&1;AP[i+1]=2*AP[i]+b;QP[i+1]=QP[i]+(1-b)*((AP[i]+1)>>>1);}
 for(let i=m-1;i>=0;i--){let b=word>>i&1;BP[i]=2*BP[i+1]+1-b;RP[i]=RP[i+1]+b*((BP[i+1]+1)>>>1);}
 for(let j=0;j+2<m;j++){let x=word>>j&7;if(x===0||x===7)continue;let u=x&1,v=x>>1&1,w=x>>2;const i=j+3;
 if((j===0?x===0:!(word&1))||(i===m?x===7:((word>>>(m-1))&1)))continue;
 const a=AP[j],b=BP[i], al=+(j===0||!(word>>(j-1)&1)),be=+(i===m||(word>>i&1));const D=4*a*b+2*(2+2*QP[j]+2*RP[i]-al-be)+(2-u-v)*(a+be)+(v+w)*(b+al)+(w-u)*(a+b+1);
 let q=QP[m]+D/2-N*N;if(q<=L||q>=U)continue;raw++;let H=2*(q+N*N)+1;let k=q-L-1;if(!one[k]&&!newer[k]){newCount++;newer[k]=1;if(!terminal[k])beyond++;if(!wit[0])wit[0]=[2*(q+N*N)+1,word,j,m];if(H%3!==0&&!wit[1])wit[1]=[H,word,j,m];if(!wit.prime){let good=true;for(let p=3;p*p<=H;p+=2)if(H%p===0){good=false;break;}if(good)wit.prime=[H,word,j,m];}}
 }}counts.push([m,raw,newCount]);}
return {r,mlo,mhi,one:one.reduce((s,x)=>s+x,0),newer:newer.reduce((s,x)=>s+x,0),beyond,counts,wit};
};
const r=solve(10,21,23);
if(r.one!==371||r.newer!==345||r.beyond!==202||r.wit.prime[0]!==2100821)throw Error("census");
```
