# A joint small-prime wheel pins the Gilbreath seed in eleven gaps

The [mod-five-only test](https://github.com/eliottcassidy2000/math/blob/c2ba808f5740c72d29a9a7513c8339b4cf7894ac/research/gilbreath-mod-five-wheel-zero-exact-reads.md) needs 29 source columns to pin the first three half-gaps. Allow the union of prime exclusions from the odd primes at most 31, still with no exact anchor or gap read. Then the shortest prefix is **11**. At width 10 the full wheel still allows the initial triple (1,1,26); at 11, the subwheel {3,5,11,13} already leaves only (1,1,2). At width 11 at least four distinct primes from the stated menu are necessary. Exactly eight four-prime wheels work:

    {3,5,11,13}, {3,7,11,13}, {3,5,11,17}, {3,5,13,19},
    {3,5,17,19}, {3,5,13,29}, {3,5,17,29}, {3,7,17,29}.

The prefix lower bound is monotone: truncate the width-10 witness to get an alternative at every shorter width of at least three, even for the full wheel. The prime-count lower bound is an exact finite subset search, not a claim about which individual pair of endpoint and prime checks is indispensable. The inferred triple is exactly the input to the prior twelve-level reset proof, so its row-64 conclusion is unchanged. This is for measured mod-8 colors and cap 36, not an unconditional prime-gap theorem.

Replay: in the linked mod-five replay retain triples(w,q) and replace its single-prime filter by `if(q.some(z=>p!==z&&p%z===0))continue;`. Then run:
~~~js
const P=[3,5,7,11,13,17,19,23,29,31];
if(triples(10,P).length!==2)throw Error("width lower bound");
let min=11,out=[];
for(let m=1;m<1<<P.length;m++){
 const q=P.filter((_,i)=>(m>>i)&1);
 if(q.length>min||triples(11,q).length!==1)continue;
 if(q.length<min){min=q.length;out=[];}
 out.push(q.join());
}
const want=["3,5,11,13","3,7,11,13","3,5,11,17","3,5,13,19",
            "3,5,17,19","3,5,13,29","3,5,17,29","3,7,17,29"];
if(min!==4||String(out)!==String(want))throw Error("wheel menu");
~~~
