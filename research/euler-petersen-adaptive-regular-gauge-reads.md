# Sharp adaptive budgets for the twelve regular Petersen gauges

The [fixed gauge atlas](shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md) gives five reads without noise and eight with one wrong reply. With feedback and no physical reread, the sharp worst-case budgets are **four and seven** respectively. Three noiseless binary replies have only eight transcripts; six replies with one possible lie require 12·7=84 transcripts, exceeding 64. For the latter, pad to six unread sites after early stopping; for each input the six distinct first-lie positions and the no-lie run yield different transcripts.

Here is a complete upper-bound replay. A and B are the surviving zero- and one-error candidates, M the still unread signs. The code also specifies the strategy: ask the least index whose two successors are both feasible. A leaf with no surviving candidates is harmless.

```python
from functools import cache
words=[0,110,117,158,179,201,285,299,338,420,455,504]
P=[1268,1434,1614,2282,2396,2710,3366,3640,4032]
assert P==[sum((w>>i&1)<<j for j,w in enumerate(words)) for i in range(9)]

@cache
def win(M,A,B,d):
    if (A|B).bit_count()<=1: return True
    if not d or (d+1)*A.bit_count()+B.bit_count()>2**d: return False
    for i,p in enumerate(P):
        if M>>i&1:
            m=M^(1<<i)
            if (win(m,A&~p,(B&~p)|(A&p),d-1)
                and win(m,A&p,(B&p)|(A&~p),d-1)):
                return True
    return False

assert win(511,0,4095,4) # no errors left
assert win(511,4095,0,7) # one error allowed
```

These are reads of relative gauge signs, not arbitrary physical edges or unrestricted switches.
