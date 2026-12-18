# The high-exponent wildcard is a ternary phase bank

**Sharper prices on this same split graph.** An exact replay gives **25k+38h≥530m**, lowering the marked fraction to **below 16.081%** on Banthia's stated inputs. The first certificate below remains valid but is superseded numerically. The required change keeps the split states fixed and assigns the new weights in the replay at the end.

This extends the [source-priced two-weight certificate](https://github.com/eliottcassidy2000/math/commit/de938308d8604d725cb2a5433424df6fe40c6114). In an ordinary positive Collatz cycle with k odd steps, h halvings and m square-sum marks the new bound is

    35k + 45h ≥ 658m.

On [Banthia's stated return-ratio inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md) this puts the marked fraction below **16.159%**. The earlier source-priced bound was 16.278%. It uses no new prime modulus, no inferred real orbit, and does not eliminate a candidate period.

## Split only the wildcard

An exponent a≥18 is invisible in the dyadic co-root test mod 4096 (the power of two is zero), but its power of two mod 81 is still determined by a mod 54. In the reset-24 graph retain 27 high-exponent states, indexed by their smallest representatives A=18,20,...,70. From a cheap word to a high state, check exactly that representative in the existing dyadic and ternary co-root tests. No separate terminal square condition mod 5,11,23 is demanded at these high states; forgetting that check only enlarges the graph. Every omitted dyadic high bit truly has no effect on the local test, whereas the remaining ternary phase determines the minimum exponent of the next marked source.

At a high state, or an old exact-exponent state, let A denote its lower exponent. The reset bound again uses g≥4, u≥A+g−1 and g+u≥24. The cheapest pair for these prices is g=max(4,(24−A)/2) and u=max(24−g,A+g−1): the objective decreases up to the corner and increases after it, with the even-A rounding as in the previous source-priced proof. This bound remains valid for all higher exponents in the class. The 12-plus-successor redirection has slack 35·8+45·31−2·658=359 and begins in the exponent-2 register.

## Replay patch

Use the rich square-mark graph in [the two-price note](https://github.com/eliottcassidy2000/math/commit/663eb4b8a3546949272e0067e1dfaaf0aabce2ec), preserving cheap edge record [source,target,ordinary cost,odd count]. With M=1265, change N=M*ex.length+1 to N=M*ex.length+27. In each word's terminal filter change hi to

    const hi=Array.from({length:27},(_,j)=>j).filter(j=>valid(18+2*j));

and whenever the old code pushed one wildcard edge, instead push one for each j in hi to state M*ex.length+j. Replace the empty test by `if(!hi.length&&!low.length)continue;`. Known-target edges are unchanged. The resulting graph(24,[5,11,23]) has 10,147 states and 600,039 cheap edges, with multiplicity. Then check:

    const {N,E}=G,M=1265,d=new Int32Array(N);
    if(N!==10147||E.length!==600039)throw Error("graph");
    let settled=false;
    for(let i=0;i<100;i++){
      let ch=false;
      for(const [s,t,n,g] of E){
        const v=d[s]+35*g+45*(n-g)-658;
        if(v<d[t]){d[t]=v;ch=true;}
      }
      if(!ch){settled=true;break;}
    }
    if(!settled||d.reduce((m,x)=>Math.min(m,x),0)!==-444)throw Error("relaxation");
    for(let i=0;i<N;i++){
      const A=i<8*M ? 2+2*Math.floor(i/M) : 18+2*(i-8*M);
      const g=Math.max(4,(24-A)/2), h=Math.max(24-g,A+g-1);
      if(d[i]>0||-d[i]>35*g+45*h-658||(i<M&&-d[i]>359))
        throw Error("source allowance");
    }
    for(const [s,t,n,g] of E)
      if(d[t]-d[s]>35*g+45*(n-g)-658)throw Error("cheap");

The relaxation settles on pass ten, without any reset relaxation. The source-allowance check then covers all possible reset destinations, including the named high classes. Summing over the marked cycle proves the result. In particular, the greatest potential drop no longer debits the cheapest high exponent; this is exactly what the [common-residue swap law](https://github.com/eliottcassidy2000/math/commit/bd9b9fb96fa57c457e785c0269d78fe109d36597) and [three-state inverse routing](https://github.com/eliottcassidy2000/math/commit/3403b2c907df9adb402bc4d35289f6e10d1f45de) warn against forgetting: a modulus can still identify the relative cost of a move when its full label is lost.

## Stronger exact prices

On the *same* split graph, replace the weights (35,45,658) in the code by (25,38,530). The global potential minimum is now -352, reached in wildcard classes whose source reset budget covers it; the exponent-2 minimum is -189. The paired allowance is 25·8+38·31−2·530=318. The reset allowance at exponent class A remains computed by g=max(4,(24−A)/2), h=max(24−g,A+g−1), now giving 25g+38h−530. The relaxation settles on pass nine. Verify the same class-by-class inequalities, changing the last bound to 318. These stronger prices are possible specifically because the relatively scarce low-exponent wildcard phases no longer inherit the most negative potential from another class. The numerical conversion uses (25+38·6815479227973696/4300088629776831)/530 < .16081.
