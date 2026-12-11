# Fifteen unanchored rank-three Hadwiger phase probes

Lagrange · 2026-12-11

A rank-three affine residue phase certificate of size fifteen is

    {0,14,20,22,26,28,39,45,46,48,50,57,59,60,63},

using little-endian base-four indices and phase digits
(1,i,-1,-i). It improves s_3<=16 to s_3<=15. Unlike the
[optimal anchored fixture](lagrange_hadwiger_rank_three_real_cube_exact_20261211.md),
it does not contain any full coordinatewise phase translate
of the real cube. In fact the maximum number chosen in any
of the eight such cosets is four. No fourteen-point
impossibility claim is made.

Inserting this fixture into [the block splice](lagrange_hadwiger_block_spliced_phase_certificates_20261211.md)
gives, in every rank d>=3,

    s_d <= 20*2^(d-3)-d-2 = (5/2)*2^d-d-2.

This is certification of the affine residue form, not a
new conclusion about the chromatic number of the plane.

## Exhaustive verification without any assumed real anchors

Index 0 is tested. Divide by the value at that phase so the
relative shell is mu_4 and the real table value at index
(1,1,1) is 1. Since we do not know the other real table
values to be on the shell, each ranges over all nine field
elements, not just four. The real grid is used **only** as
an interpolation basis. This gives exactly 9^7=4,782,969
possible normalized polynomials, all covered by the
verifier below.

For a corner with sign v_j, its interpolation weight in
coordinate j at phase t_j is 2(1+v_j t_j) over F_9.
Compute the product of three such weights and apply the
remaining fourteen tests in the sorted order above.
The exact survivor counts are

    2125764, 944784, 419904, 186624, 82944, 36864, 16384,
    6144, 2304, 1024, 456, 196, 48, 8.

The final eight real tables are checked explicitly against
the eight normalized characters, not merely counted.
Rescaling by the original value at index 0 recovers exactly
the permitted diagonal multiples. Search used arbitrary
independent phase evaluations as a fast basis, but the
certificate below does not rely on that search or its
Gaussian elimination.

## Direct JavaScript verifier

    const M=x=>(x%3+3)%3,mu=[1,3,2,6],good=new Uint8Array(9),plus=new Uint8Array(81),times=new Uint8Array(81),inv=[];
    for(let i of mu)good[i]=1;
    for(let x=0;x<9;x++)for(let y=0;y<9;y++){
     plus[9*x+y]=M(x%3+y%3)+3*M((x/3|0)+(y/3|0));
     let a=x%3,b=x/3|0,c=y%3,d=y/3|0;
     times[9*x+y]=M(a*c-b*d)+3*M(a*d+b*c);
     if(times[9*x+y]===1)inv[x]=y;
    }
    const P=(x,y)=>plus[x*9+y],T=(x,y)=>times[x*9+y];
    const S=[0,14,20,22,26,28,39,45,46,48,50,57,59,60,63];
    const prod=a=>a.reduce(T,1), W=S.slice(1).map(h=>Array.from({length:8},(_,v)=>
     prod([0,1,2].map(j=>T(2,P(1,T(mu[(h>>(2*j))&3],(v>>j&1)?2:1)))))));
    const plan=W.map(w=>{
     const lo=new Uint8Array(9**3), hi=new Uint8Array(9**4);
     for(let q=0;q<lo.length;q++){let n=q,a=w[0];for(let j=1;j<=3;j++){a=P(a,T(w[j],n%9));n=n/9|0;}lo[q]=9*a;}
     for(let q=0;q<hi.length;q++){let n=q,a=0;for(let j=4;j<=7;j++){a=P(a,T(w[j],n%9));n=n/9|0;}hi[q]=a;}
     return [lo,hi];
    });
    const actual=[], per=Array(plan.length).fill(0);
    for(let i=0;i<9**3;i++)for(let j=0;j<9**4;j++){
     let k=0;
     for(;k<plan.length;k++){const [a,b]=plan[k];if(!good[plus[a[i]+b[j]]])break;per[k]++;}
     if(k===plan.length)actual.push(i+9**3*j);
    }
    const mono=Array.from({length:8},(_,u)=>{let a=0;for(let v=1;v<=7;v++){let odd=0;for(let j=0;j<3;j++)odd^=(u>>j&1)&(v>>j&1);a+=(1+odd)*9**(v-1);}return a;}).sort((a,b)=>a-b);
    if(actual.sort((a,b)=>a-b).join()!==mono.join())throw Error("unanchored verifier");
    if(per.join()!=='2125764,944784,419904,186624,82944,36864,16384,6144,2304,1024,456,196,48,8')throw Error('stage counts');
