# Refine just the costly reset: a sharp 7433 square-mark certificate

[Cauchy's 13-mark sharp walk](https://github.com/eliottcassidy2000/math/blob/dd38cb7bce608bfd54d6e16b58af0104ab20ac95/research/cauchy-collatz-mod7-selective-fixed-price-sharp-6891.md) and [Shannon's small quotient](https://github.com/eliottcassidy2000/math/blob/b1fd6f94e202e644ef8828f900cf3aa2233ec714/research/collatz-selective-lift-seven-state-exact-two-price-optima.md) identify one generic reset as the limiting transition. Retain the actual 24-move words at *only its source*, base state 2247. Keep the previous selective mod-7 transport elsewhere. The new exact fixed-price inequality is

    350k + 532h ≥ 7433m,

equivalently 25k+38h ≥ (530+13/14)m. At h/k=log₂3 this puts m/k below 16.053%; for finite cycles the formula with the actual h/k is the statement. It is necessary for an ordinary positive +1 cycle, and sharp for this relaxation, not a cycle construction.

## The one reset that changes

State 2247 has source exponent 4 and residue 982 modulo 5·11·23. A gap with 24 ordinary steps and 10 odd steps has exactly 14 halvings. The nine exponents after its leading 4 consist of eight 1s and one 2; the last exponent must be odd, leaving eight words. The previous local tests at 81 and 4096, exact transport at 5,11,23 and the marked mod-7 square tests give just **two** old-slack-one lifted arcs: 15729→48040 and 15732→48036, in numbering lift(i,x)=7i+x. Both use the 2 in the eighth post-leading position; both end at exponent 12 with label residue 537 mod 1265. All other retained branches of these words have old slack at least 15.

The wildcard reset is still needed for all other gaps from this state. But if a 24-step gap uses ≤9 odd steps it costs at least 25·9+38·15=795. A gap of n≥25 has h≥ceil((n+3)/2)≥14 because of the leading 4, so its cost 25n+13h is at least 807. We may therefore raise only this generic allowance from 782 to 795, retaining the eight word cases separately. The rest of the graph is unchanged.

## Exact certificate and sharp witness

Use Euler's [original graph builder and old potential](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06): G=graph(24,[5,11,23]), d=chk(G,25,38,530). Use the same two auxiliary reset vertices, all old slack values s, and the same selective mod-7 tests on the three named triangle edges. For the one reset use its new allowance and the additional exact edges. On this graph the integer inequality is R(v)−R(u)≥14m_e−13s_e.

For reproducibility, the exact arc insert is below; E holds records [lift source, lift target, mark count, old slack]. Retain all edges of slack ≤36 including both auxiliary types, and reset-source slack increases by 13 at base state 2247. A reset edge from source i into the first auxiliary has slack d[i]+cap(i), including the stated increase; the deferred pair has slack d[i]+318 for exponent 2; both exits from auxiliary vertices to state i have slack −d[i] and mark count zero.

    const M=1265,src=2247,R0=982,ps=[5,11,23,7];
    const S=ps.map(p=>new Set(Array.from({length:p},(_,x)=>x*x%p)));
    const inv=(v,m)=>{for(let j=1;j<m;j++)if(j*v%m===1)return j;throw Error("inverse")};
    const image=(r,w,m)=>{for(const e of w)r=(3*r+1)*inv(pw(e,m),m)%m;return r};
    const hit=(e,x,j)=>{const p=ps[j],b=pw(e,p);return S[j].has(((b+3)*(x%p)+1)*inv(b,p)%p)};
    for(let i=0;i<8;i++){
      const w=Array(9).fill(1);w[i]=2;
      const word=[4,...w], r=image(R0,word,M);
      for(let c=2;c<=70;c+=2){
        if(!local(4,w,c,81,3)||!local(4,w,c,4096,2))continue;
        if(c<18&&![0,1,2].every(j=>hit(c,r,j)))continue;
        const k=c<18?(c/2-1)*M+r:8*M+(c-18)/2;
        for(let x=0;x<7;x++){
          const y=image(x,word,7);
          if(hit(4,x,3)&&hit(c,y,3))E.push([7*src+x,7*k+y,1,d[src]+252-d[k]]);
        }
      }
    }

The high exponent uses one of the same 27 classes 18+2i; the old local filters and the new mod-7 test are constant on those classes. Keep all 34 extra edges (two at slack 1 and the other 32 at slack 214 or more). Together with the cutoff on the old edges and the raised reset, there are 203,749 edges total.

    let R=new Int32Array(71031),passes=0;
    for(;passes<25;passes++){
      let changed=false;
      for(const [i,j,m,s]of E){
        const z=R[i]+14*m-13*s;
        if(z>R[j]){R[j]=z;changed=true}
      }
      if(!changed)break;
    }
    if(passes===25||R.reduce((a,b)=>Math.max(a,b),0)!==266 ||
       E.some(([i,j,m,s])=>R[j]-R[i]<14*m-13*s))throw Error("certificate");

All omitted edges have slack ≥37, so 13·37>266+28 pays the maximum possible rank difference and mark charge. The verified potential 14d−R telescopes to the stated inequality. The old Cauchy witness still closes by the generic reset, now spending 14 slack for 13 marks:
     
    8610 11620 16422 63 35 33460 10234 15729 71029 11042
    10098 13244 17402 3773 8610.

Thus no better bound is possible at these fixed prices without another refinement. The next named gap is now the 24-move, 9-odd reset class rather than the 10-odd one. The technique joins [source-specific fallback](https://github.com/eliottcassidy2000/math/commit/de938308d8604d725cb2a5433424df6fe40c6114), the [marked Collatz window compiler](https://github.com/eliottcassidy2000/math/commit/07ee0f9dd0d2168a3dcc6de84f00ad740ada97e8), and the [critical-seam lift](https://github.com/eliottcassidy2000/math/commit/80636e93b264c30580ac500044fea1e78d0cec06): split just the transition where all three constraints matter.
