# Exact odd-depth windows from the reciprocal-height budget

Let n be the minimum of a component not reaching one. At a native endpoint taking p odd departures and E shortcuts, a legal inverse candidate taking k odd departures and h shortcuts has seed w<n Q rho, with Q the native correction product and rho=2^(h−E)3^(p−k). So every legal candidate with rho<exp(−B) is impossible when log Q<=B. This does not make a trial inverse legal.

For d=|k−p|>0, put a=floor(log_2(3^d)). The largest strictly subunit ratios in the two orientations are 2^a/3^d and 3^d/2^(a+1). All other subunit ratios are smaller. Using [Hadamard's certified grid bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1798187298968589) on the distinct native segment gives:

| All departures above | Upper B (rounded up) | Every strictly cheaper slope excluded for | First offset where this particular budget no longer certifies all cheaper slopes |
|---|---:|---:|---:|
| 2^32 | .164612747 | d<=1 | 2, ratio 8/9 |
| 2^71 | .024010508 | d<=11 | 12, ratio 2^19/3^12 |
| 2^100 | .006793823 | d<=52 | 53, ratio 2^84/3^53 |

Same-depth exponent savings are excluded in all three rows. Crude rigorous Taylor brackets suffice for the boundaries: 1−B<exp(−B)<1−B+B²/2. The left inequality certifies every former offset; the right verifies the listed specific first unresolved ratio. This is a boundary of the comparison budget, not an existence claim about an integer competitor. It applies on all depths for the minimum of a hypothetical escaping component and to distinct prefixes for a cyclic component, under the respective height assumptions.

```js
console.log(Function("const rows=[[164612747n,2],[24010508n,12],[6793823n,53]],den=10n**9n,out=[];\nfor(const [t,D] of rows){\n let M=1n,w=0n,N=1n;\n for(let d=1;d<=D;d++){\n  M*=3n;\n  const h=M.toString(2).length-1, q=1n<<BigInt(h);\n  for(const [a,b] of [[q,M],[M,2n*q]]){\n   if(d<D&&a*den>=b*(den-t))throw Error(\"prior not certified\");\n   if(d===D&&a*2n*den*den>b*(2n*den*den-2n*den*t+t*t)){w=a;N=b;}\n  }\n }\n if(!w)throw Error(\"missing boundary\");\n out.push([D,String(w)+\"/\"+String(N)]);\n}\nreturn out;")());
```
