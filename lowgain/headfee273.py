"""Deterministic orders for the two-direction residual matching bound."""
import fullfee273 as full

FIRST=(-4,-14,-3,-1,-2,-18,-13,-15,126,180,198,240,336,396)
SMALL=(70,210,330,462,490,280,616,700,660)
ELEVEN=(352,880,660,330,462,616)
SEVEN=(70,210,280,420,490,448,672,616,630,462,378)
END=(126,180,198,240,336,396,1008,-16,-17,-19,-20,-21,-24,-6)

def plan(doc,joint):
    h=doc[0][0]
    order=FIRST+(SMALL if h in (24,40) else ())+ELEVEN+SEVEN+END
    return tuple(dict.fromkeys(x for x in order if x in joint.names))[:20]

def discount(doc,joint,limit=16000,show=False,depths=(13,16,19)):
    order=plan(doc,joint)
    return full.discount(doc,joint,plan=order,
                         depths=tuple(d for d in depths if d<=len(order)),
                         limit=limit,show=show)
