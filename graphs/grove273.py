import gzip,json
from status273 import store
folder=store/'rigid'
def path(task,seq=None):
    return folder/(task if seq is None else task+'_'+str(seq)+'.gz')
def data(f):
    with gzip.open(f,'rt',encoding='ascii')as g:return json.load(g)
