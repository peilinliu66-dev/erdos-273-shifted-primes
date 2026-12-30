"""Head-specific deterministic branch orders for the quickfee273 bound."""
import quickfee273 as quick
import edgefee273 as edge
PLAN191=(-4,-14,-3,-1,-2,180,126,198,240,336,-18,-13,-15,-16,-20,-17,396,-24,-19,-21,-6,1008,-22,-9)

def options(doc,joint):
    h=doc[0][0]
    if h in (24,40):plan=quick.PLAN
    elif h==191:plan=PLAN191
    else:plan=None
    if h in (1,2):depths=(11,15,17)
    elif h==191:depths=(10,15,19,21)
    elif h==40:depths=(10,15,19,21)
    elif h==24:depths=(10,13,15,17)
    else:depths=(11,15,19)
    if plan is None:
        which=edge.tr.DEFAULT[:5]+tuple(x for x in edge.POS if x in joint.names)+edge.tr.DEFAULT[5:]
    else:which=tuple(i for i in plan if i in joint.names)
    return which,tuple(d for d in depths if d<=len(which))

def discount(doc,joint,limit=10500,show=False):
    which,depths=options(doc,joint)
    return quick.discount(doc,joint,which,depths,limit=limit,show=show)
