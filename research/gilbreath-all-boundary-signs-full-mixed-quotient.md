# Every single boundary mark has the full mixed fourth-bit span

Extend [the paired-edit theorem](https://github.com/eliottcassidy2000/math/blob/c8a6274f14dfb93dd1f9ec5ed9a90a9dfd354fef/research/gilbreath-paired-invisible-edits-full-fourth-bit-span.md) to **every** location B of a single negative gate (B,0), at every dyadic width P≥8. The all-positive case is B=0. The divided mixed responses of individually mod-four-invisible gates span all even interior masks, of rank P−3. This concerns paired experiments, not the fourth bit on a single lower-bit fiber.

For earlier gate (u,i) and witness (v,j), its mixed response is exactly the earlier mask if the bridge binomial is odd and the later gate's activation is odd; otherwise the response is zero. The activation of an invisible gate is its one-carry indicator XOR the boundary test A(v,j)=[B>v and j is a submask of B−v]. These are the two formulas in the linked proof.

Use induction, lifting each pair of gates via (u,i)→(2u,2i+e) for e=0,1, the same e for both gates. Carry counts and bridge parities are unchanged. The even copy inherits boundary mark floor(B/2). The odd copy inherits that same mark if B is odd and no mark if B is even: the extra low bit in the Lucas test is exactly the condition for the mark to be seen. Thus the even-mask spaces are available separately on {2,4,…,P−4} and {3,5,…,P−3}.

Three links complete the induction for P≥16, all from earlier gates (1,i) at i=1,3,P−3. In each row just below, both witnesses are invisible and have odd bridge parity. The first witness has one-carry indicator zero and the second has indicator one.
```
i       first witness       second witness
1       (3,1)               (5,1)
3       (6,2)               (10,2)
P−3     (3,P−5)             (5,P−7)
```
In each row the boundary-test support of the second witness is contained in that of the first. In row one the supports are respectively the even B≥4 and even B≥6 (first then second). In row two they are B≥8 and B≥12, both B≡0 or 1 mod 4. In row three both are exactly B=P−2: the available shift argument can only be j or j+1, and j is odd. Hence the witnesses cannot both be inactive. The three links connect the two blocks and attach 1 and P−2. The rank cannot exceed P−3 since every mixed mask is even and misses both outer endpoints.

The width-eight base is a finite case. Here is a complete replay which also tests the induction at larger widths:
```js
function profile(P,B){const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c};let G=[],R=new Map(),z=[];for(let u=1;u<P-1;u++){const n=P-1-u;for(let i=1;i<n;i++){let c=pc(i)+pc(u)-pc(i+u);if(!c)continue;let mask=0n;for(let b=u;;b=(b-1)&u){mask|=1n<<BigInt(i+b);if(!b)break}G.push({u,i,mask,a:(c===1)!==(B>u&&(i&(B-u))===i)});}let A=G.filter(g=>g.u===u&&g.a);for(let h of A)for(let g of G){let a=g.i-h.i,b=h.u-g.u;if(b<=0||a<0||(a&b)!==a)continue;let m=g.mask;while(m){let t=m.toString(2).length;if(R.has(t))m^=R.get(t);else{R.set(t,m);break}}}if(R.size===P-3)return u;}return null;}
for (const P of [8,16,32,64]) for (let B=0;B<P;B++) {
 if (profile(P,B)===null) throw Error([P,B]);
}
```

There is no prime-gap realization or height bound in this claim. The earlier split and blindness examples now all have the same repair mechanism: nested boundary-test supports, rather than a separate case for each special mark.
