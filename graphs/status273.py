"""Consolidate completed head subtrees and their replay arguments. Run in graphs/."""
from pathlib import Path
from collections import Counter
import json,re,sys
from functools import cache
store=Path('D:/JSP273_tmp_20261229/graphs')
@cache
def counter(name,d):
    with (store/(name+'.'+str(d)+'.open')).open() as f:
        return Counter(int(x.split(' ',1)[0])for x in f if x.strip())
roots=[('pH7',7,0,24),('pD',7,24,48),('mC8',8,48,96),('mB',8,96,144),('pA9',9,144,303)]
a=[
 ('pA9','bmA',9,9,144,303,'bm1'),('mB','bmB',8,8,96,144,'bm1'),('bmB','bB9',8,9,96,144,'bm1'),
 ('mC8','bmC',8,8,48,96,'bm1'),('bmC','bC9',8,9,48,96,'bm1'),
 ('pD','mD8',7,8,24,48,'mnew'),('mD8','bmD',8,8,24,48,'bm1'),
 ('pH7','bmH',7,7,0,24,'bm1'),('bmH','bH8',7,8,0,24,'bm1')]
b=[]
for x,y,z,p in zip('ABC',[160,133,163],[1000,517,501],['bmA','bB9','bC9']):
 b.extend([(p,'sm'+x,9,10,1,y,'bmP',1),('sm'+x,'tn'+x,10,11,1,1024,'bP6',0),('tn'+x,'u'+x,11,12,1,101,'bP6',0),(p,'med'+x,9,10,y,z,'bP6',1)])
c=[
 ('uA','vA',12,13,1,1024),('uB','vB',12,13,1,1024),('uC','vC',12,13,1,120),('bmD','vD',8,9,1,800),
 ('vA','wA',13,15,1,100),('vB','wB',13,14,1,100),('vC','wC',13,14,1,65),('medC','wMed',10,11,1,275),
 ('wB','xB',14,15,1,300),('wC','xC',14,15,1,300),('medB','vMedB',10,11,1,600),('medA','vMedA',10,11,1,300)
]
c.extend([
 ('tnA','yA',11,12,101,1000),('xB','yB',15,16,1,160),('xC','yC',15,16,1,120),('wMed','yMC',11,12,1,200),
 ('yA','zMA',12,13,1,700),('yB','zB',16,17,1,200),('yC','zC',16,17,1,200),('yMC','zMC',12,14,1,150)
])
c.extend([
 ('vMedB','aU',11,12,1,380),('uC','bU',12,13,120,300),('tnC','cU',11,12,101,488),('vC','dU',13,14,65,400)
])
c.extend([
 ('zC','f59',17,17,1,10),('zC','fC',17,17,10,600),('zB','f96',17,17,1,50),('zB','fB',17,17,50,1100),('f96','g96',17,17,1,2),('aU','f127',12,14,1,80)
])
c.extend([
 ('fC','g93',17,17,1,5,'bS10'),('fC','g91',17,17,5,100,'bS10'),('f127','g127',14,16,1,80,'bS10'),('vD','g42',9,10,1,396,'bS10')
])
c.extend([
 ('g127','h127',16,17,1,80,'bS10'),('aU','h122',12,13,1,225,'bS10'),('tnB','h128',11,12,101,337,'bS10')
])
c.extend([
 ('g91','abc91',17,17,1,20,'bABC'), ('h127','abc127',17,17,1,80,'bABC'), ('fB','abc139',17,17,1,121,'bABC'),
])
c.extend([
 ('abc139','a139x',17,17,1,10,'bABC'), ('abc127','a127x',17,17,1,50,'bABC'), ('fB','abc138',17,17,121,220,'bABC'),
])
c.extend([
 ('fB','abc100',17,17,220,480,'bABC'), ('abc138','ab138',17,17,1,80,'bABC'), ('yMC','ay12',12,13,200,360,'bABC'),
])
c.extend([
 ('cU','ac12',12,12,1,1000,'bABC'),
])
c.extend([
 ('h122','ah13',13,14,20,550,'bABC'),
])
c.extend([
 ('ah13','ab122',14,15,1,12,'bABC'),
])
c.extend([
 ('dU','ad14',14,15,1,1000,'bABC'),('bU','ab13',13,14,1,1000,'bABC'),('ac12','ab87',12,13,1,160,'bABC'),('vMedA','a168',11,12,1,500,'bABC'),('h128','ab128',12,13,1,650,'bABC'),('g42','a42',10,11,1,550,'bABC'),('ay12','ab79',13,14,1,200,'bABC'),
])
c.extend([
 ('aU','ac130',12,13,221,600,'bABC'),('vD','acD',9,10,397,525,'bABC'),
])
c.extend([
 ('acD','ad32',10,12,1,100,'bABC'),
])
c.extend([
 ('ad14','ad89',15,16,1,300,'bABC'),('wMed','acW',11,12,200,446,'bABC'),('vMedB','acB',11,12,380,680,'bABC'),
])
c.extend([
 ('ab13','ad53',14,15,1,300,'bABC'),('ah13','ac119',14,15,4,600,'bABC'),('acW','ad90',12,13,1,200,'bABC'),
])
c.extend([
 ('ab79','ad79',14,15,1,200,'bABC'),
])
c.extend([
 ('ac12','ac81',12,13,161,700,'bABC'),('medA','acma',10,11,500,1500,'bABC'),
])
c.extend([
 ('ad90','ae90',13,15,1,100,'bABC'),
])
c.extend([
 ('ab87','ad87',13,14,1,350,'bABC'),
])
c.extend([
 ('a168','ae168',12,13,1,500,'bABC'),
])
c.extend([
 ('acB','adB',12,13,1,380,'bABC'),
])
c.extend([
 ('ac130','ae130',13,14,1,420,'bABC'),
])
c.extend([
 ('ae90','af90',15,17,1,100,'bABC'),
])
c.extend([
 ('ad14','ae54',15,16,301,500,'bABC'),
])
c.extend([
 ('acD','ae47',10,11,400,600,'bABC'),
])
c.extend([
 ('ad89','ae89',16,17,1,400,'bABC'),
])
c.extend([
 ('a127x','fo127',17,17,1,32,'bABC'),('ab138','fo138',17,17,1,51,'bABC'),
])
c.extend([
 ('fo138','tr138',17,17,1,51,'bABC'),
])
c.extend([
 ('fo127','tr127',17,17,1,32,'bABC'),
])
c.extend([
 ('abc100','tr100',17,17,1,210,'bABC'),
])
c.extend([
 ('tr127','bi127',17,17,1,20,'bABC'), ('tr138','bi138',17,17,1,30,'bABC'), ('tr100','bi100',17,17,1,150,'bABC'), ('ae89','bi89',17,17,1,2000,'bABC'), ('ad79','bi79',15,15,1,350,'bABC'), ('ad53','bi53',15,15,1,450,'bABC'), ('adB','bi136',13,13,1,260,'bABC'),
])
c.extend([
 ('af90','tr90',17,17,1,300,'bABC'),
])
c.extend([
 ('ae54','bi54',16,16,1,900,'bABC'), ('ac119','bi119',15,15,1,1250,'bABC'), ('acB','bi105',12,12,400,500,'bABC'), ('ad87','bi87',14,14,1,560,'bABC'), ('ae130','bi130',14,14,1,510,'bABC'), ('ae168','bi168',13,13,1,700,'bABC'),
])
c.extend([
 ('ac81','bi81',13,13,1,2200,'bABC'), ('acW','bi50',12,12,200,600,'bABC'),
])
c.extend([
 ('tr90','bi90',17,17,1,300,'bABC'), ('ab128','bi128',13,13,1,1000,'bABC'), ('adB','bi118',13,13,300,1200,'bABC'), ('zMA','bi167',13,13,1,1300,'bABC'),
])
c.extend([
 ('ab13','bi48',14,14,400,800,'bABC'),
])
c.extend([
 ('ae47','bi47',11,11,1,1900,'bABC'), ('a42','bi42',11,11,1,1200,'bABC'), ('acma','biA',11,11,600,1200,'bABC'),
])
c.extend([
 ('bi50','bj50',12,13,1,40,'bABC'), ('bi118','bj118',13,14,1,20,'bABC'), ('bi81','bj81',13,14,1,50,'bABC'), ('bi48','bj48',14,15,1,15,'bABC'), ('vMedB','biB',11,11,700,1900,'bABC'),
])
c.extend([
 ('bB9','biB1',9,9,520,1120,'bABC'),
])
c.extend([
 ('bj118','bk118',14,15,1,5,'bABC'),('bj48','bk48',15,16,1,6,'bABC'),
])
c.extend([
 ('bj81','bk81',14,15,1,22,'bABC'), ('bj50','bk50',13,14,1,40,'bABC'),
])
c.extend([
 ('bC9','biC1',9,9,510,1000,'bABC'),
])
c.extend([
 ('biB','bkB',11,12,1,110,'bABC'), ('bB9','biB2',9,9,1120,1400,'bABC'),
])
c.extend([
 ('vD','biD',9,9,800,1900,'bABC'),
])
c.extend([
 ('biC1','saC1',9,9,1,60,'bABC'), ('bk50','sa50',14,14,1,25,'bABC'), ('bk81','sa81',15,15,1,30,'bABC'), ('biB1','saB1',9,9,1,160,'bABC'), ('bi42','sa42',11,11,1,250,'bABC'),
])
c.extend([
 ('sa50','sb50',14,15,1,5,'bABC'), ('saC1','sbC1',9,10,1,5,'bABC'),
])
c.extend([
 ('bi47','sa47',11,11,1,230,'bABC'), ('bB9','saB3',9,9,1400,2600,'bABC'),
])
c.extend([
 ('bkB','sbB',12,12,1,70,'bABC'),
])
c.extend([
 ('saB1','sbB1',9,11,1,6,'bABC'),
])
c.extend([
 ('sbB','scB',12,14,1,9,'bABC'), ('saB3','sbB3',9,10,1,35,'bABC'),
])
c.extend([
 ('scB','sdB',14,15,1,4,'bABC'), ('sbB3','scB3',10,11,1,2,'bABC'),
])
c.extend([
 ('biC1','saC2',9,9,61,350,'bABC'),
])
c.extend([
 ('biA','saA',11,11,1,800,'bABC'),
])
c.extend([
 ('biB2','saB2',9,9,1,340,'bABC'),
])
c.extend([
 ('saB1','sbB12',9,10,60,100,'bABC'),
])
c.extend([
 ('bC9','saC3',9,9,1000,1800,'bABC'),
])
c.extend([
 ('saB2','sb98',9,11,1,20,'bABC'), ('saA','sb198',11,12,1,50,'bABC'), ('sa47','sb47',11,12,1,90,'bABC'),
])
c.extend([
 ('bmA','saAM',9,9,1,1650,'bABC'),
])
c.extend([
 ('bmA','saAM2',9,9,2600,4000,'bABC'),
])
c.extend([
 ('sb98','ma98',11,11,1,15,'bABC'),
])
c.extend([
 ('sb198','ma198',12,12,1,60,'bABC'),
])
c.extend([
 ('sb47','ma47',12,12,1,100,'bABC'), ('sa42','ma42',11,11,1,120,'bABC'),
])
c.extend([
 ('ma98','sc98',11,13,1,10,'bABC'), ('ma198','sc198',12,13,1,55,'bABC'),
])
c.extend([
 ('bmD','saD1',8,8,1000,1500,'bABC'), ('bH8','saH1',8,8,1000,1400,'bABC'),
])
c.extend([
 ('saB2','maB2',9,9,60,210,'bABC'), ('saC2','maC2',9,9,1,270,'bABC'),
])
c.extend([
 ('sc98','sd98',13,15,1,10,'bABC'), ('ma47','sc47',12,13,1,60,'bABC'),
])
c.extend([
 ('ma42','sc42',11,12,1,110,'bABC'),
])
c.extend([
 ('sd98','se98',15,17,1,10,'bABC'), ('sc47','sd47',13,15,1,20,'bABC'),
])
c.extend([
 ('sc198','sd198',13,14,1,70,'bABC'),
])
c.extend([
 ('se98','sf98',17,17,1,12,'bABC'), ('sd47','se47',15,17,1,4,'bABC'),
])
c.extend([
 ('maB2','sbB212',9,10,1,100,'bABC'),
])
c.extend([
 ('se47','sf47',17,17,1,20,'bABC'),
])
c.extend([
 ('sc42','sd42',12,13,1,175,'bABC'),
])
c.extend([
 ('sf98','sg98',17,17,1,6,'bABC'),
])
c.extend([
 ('maC2','sb86',9,10,1,95,'bABC'),
])
c.extend([
 ('sd198','se198',14,15,1,120,'bABC'),
])
c.extend([
 ('saC3','sb75',9,10,100,130,'bABC'),
])
c.extend([
 ('sf47','sg47',17,17,1,10,'bABC'),
])
c.extend([
 ('se198','sf198',15,16,1,150,'bABC'), ('sb75','sc75',10,11,1,110,'bABC'), ('sb86','sc86',10,11,1,90,'bABC'),
])
c.extend([
 ('bC9','saC4',9,9,1800,4000,'bABC'),
])
c.extend([
 ('sc75','sd75',11,13,1,30,'bABC'),
])
c.extend([
 ('sc86','sd86',11,12,1,120,'bABC'),
])
c.extend([
 ('sbB212','scB2',10,11,1,110,'bABC'),
])
c.extend([
 ('sf198','sg198',16,17,1,40,'bABC'),
])
c.extend([
 ('sg198','sh198',17,17,1,70,'bABC'), ('sd86','se86',12,13,1,100,'bABC'), ('scB2','sd133',11,12,1,100,'bABC'), ('sbB12','sc132',10,11,1,120,'bABC'),
])
c.extend([
 ('se86','sf86',13,15,1,25,'bABC'), ('sd133','se133',12,13,1,80,'bABC'),
])
c.extend([
 ('sh198','si198',17,17,1,30,'bABC'),
])
c.extend([
 ('sf86','sg86',15,17,1,7,'bABC'), ('se133','sf133',13,14,1,45,'bABC'),
])
c.extend([
 ('si198','sj198',17,17,1,3,'bABC'), ('sf133','sg133',14,15,1,40,'bABC'),
])
c.extend([
 ('bH8','saH2',8,8,1400,2500,'bABC'),
])
c.extend([
 ('sg86','na86',17,17,1,24,'bABC'), ('sg133','na133',15,15,1,70,'bABC'),
])
c.extend([
 ('maC2','naC2',9,9,100,150,'bABC'),
])
c.extend([
 ('bmD','saD3',8,8,2400,3000,'bABC'),
])
c.extend([
 ('saH2','naH2',8,8,1,280,'bABC'),
])
c.extend([
 ('sd42','na42',13,13,1,250,'bABC'), ('sc132','na132',11,11,1,150,'bABC'), ('scB2','na97',11,11,160,240,'bABC'), ('maB2','na101',9,9,100,150,'bABC'),
])
c.extend([
 ('na42','nb42',13,14,1,20,'bABC'),
])
c.extend([
 ('na132','nb132',11,13,1,5,'bABC'),
])
c.extend([
 ('nb42','nc42',14,16,1,5,'bABC'), ('na97','nb97',11,12,1,25,'bABC'), ('sbB12','na137',10,10,121,220,'bABC'),
])
c.extend([
 ('saC3','na55',9,9,130,170,'bABC'),
])
c.extend([
 ('saA','naA',11,11,200,520,'bABC'),
])
c.extend([
 ('nb97','nc97',12,13,1,17,'bABC'), ('naC2','nbC2',9,10,1,95,'bABC'),
])
c.extend([
 ('naH2','nbH2',8,9,1,100,'bABC'),
])
c.extend([
 ('nc97','nd97',13,14,1,17,'bABC'),
])
c.extend([
 ('nc42','nd42',16,17,1,12,'bABC'),
])
c.extend([
 ('nbC2','nc88',10,11,1,120,'bABC'),
])
c.extend([
 ('bmD','saD4',8,8,3000,5000,'bABC'),
])
c.extend([
 ('bmD','saD2',8,8,1500,2400,'bABC'),
])
c.extend([
 ('na55','nb55',9,10,1,90,'bABC'),
])
c.extend([
 ('nbH2','nc23',9,10,1,25,'bABC'),
])
c.extend([
 ('nd97','ne97',14,16,1,10,'bABC'), ('nbH2','nc22',9,10,26,100,'bABC'),
])
c.extend([
 ('nc23','nd23',10,11,1,5,'bABC'),
])
c.extend([
 ('nc22','nd22',10,11,1,100,'bABC'), ('nc88','nd88',11,12,1,54,'bABC'),
])
c.extend([
 ('na101','nb101',9,10,1,106,'bABC'),
])
c.extend([
 ('bC9','saC5',9,9,4000,6000,'bABC'),
])
c.extend([
 ('nd42','ne42',17,17,1,40,'bABC'),
])
c.extend([
 ('nd22','ne22',11,12,1,40,'bABC'), ('nd88','ne88',12,13,1,25,'bABC'), ('ne97','nf97',16,17,1,10,'bABC'), ('saC4','nb77',9,9,1,210,'bABC'), ('biD','na43',9,9,1,300,'bABC'),
])
c.extend([
 ('bH8','saH3',8,8,2500,3300,'bABC'),
])
c.extend([
 ('ne22','nf22',12,13,1,24,'bABC'), ('ne88','nf88',13,15,1,7,'bABC'), ('nb77','nc77',9,10,1,30,'bABC'),
])
c.extend([
 ('na43','nb43',9,10,1,70,'bABC'),
])
c.extend([
 ('nf97','ng97',17,17,1,20,'bABC'),
])
c.extend([
 ('nc77','nd77',10,11,1,20,'bABC'),
])
c.extend([
 ('nb43','nc43',10,11,1,110,'bABC'),
])
c.extend([
 ('saC3','naC3',9,9,200,500,'bABC'),
])
c.extend([
 ('nd77','ne77',11,12,1,30,'bABC'),
])
c.extend([
 ('saD1','naD1',8,8,1,600,'bABC'),
])
c.extend([
 ('ne42','nf42',17,17,1,20,'bABC'),
])
c.extend([
 ('ng97','nh97',17,17,1,17,'bABC'),
])
c.extend([
 ('saH1','naH1',8,8,1,700,'bABC'),
])
c.extend([
 ('ne77','nf77',12,13,1,20,'bABC'),
])
c.extend([
 ('nf77','ng77',13,14,1,4,'bABC'),
])
c.extend([
 ('nb101','nc101',10,11,1,150,'bABC'),
])
c.extend([
 ('maC2','na49',9,9,200,300,'bABC'), ('nc43','nd43',11,12,1,250,'bABC'),
])
c.extend([
 ('nc101','nd101',11,12,1,37,'bABC'),
])
c.extend([
 ('bH8','saH5',8,8,4200,7000,'bABC'),
])
c.extend([
 ('nb55','nc55',10,10,1,199,'bABC'),
])
c.extend([
 ('nf42','ng42',17,17,1,6,'bABC'),
])
c.extend([
 ('nd43','ne43',12,12,1,194,'bABC'),
])
c.extend([
 ('ng42','wa42',17,17,1,2,'bABC'),
])
c.extend([
 ('naC3','nbC3',9,9,1,230,'bABC'),
])
c.extend([
 ('nh97','ni97',17,17,1,6,'bABC'),
])
c.extend([
 ('ni97','wa97',17,17,1,6,'bABC'),
])
c.extend([
 ('ne43','wa43',12,12,1,73,'bABC'), ('na49','wa49',9,9,1,205,'bABC'), ('na137','wa137',10,10,1,220,'bABC'),
])
c.extend([
 ('nc55','wa55',10,10,1,200,'bABC'),
])
c.extend([
 ('nbC3','waC3',9,9,1,187,'bABC'),
])
c.extend([
 ('saH2','waH2',8,8,510,540,'bABC'),
])
c.extend([
 ('naD1','waD1',8,8,1,366,'bABC'),
])
c.extend([
 ('wa55','wb55',10,10,1,135,'bABC'),
])
c.extend([
 ('naA','waA',11,11,1,550,'bABC'),
])
c.extend([
 ('waH2','wbH2',8,9,1,146,'bABC'),
])
c.extend([
 ('wbH2','wcH2',9,10,1,4,'bABC'),
])
c.extend([
 ('saH3','waH3',8,8,540,570,'bABC'),
])
c.extend([
 ('wa43','wb43',12,12,1,52,'bABC'),
])
c.extend([
 ('wb55','wc55',10,11,1,99,'bABC'), ('waD1','wb33',8,9,1,260,'bABC'),
])
c.extend([
 ('waC3','wb80',9,10,165,175,'bABC'), ('wa49','wb49',9,10,1,205,'bABC'),
])
c.extend([
 ('wb43','wc43',12,13,1,40,'bABC'),
])
c.extend([
 ('wb33','wc33',9,10,1,155,'bABC'),
])
c.extend([
 ('waH3','wb19',8,9,1,276,'bABC'),
])
c.extend([
 ('saC4','waC4',9,9,370,381,'bABC'),
])
c.extend([
 ('wc33','wd33',10,11,1,57,'bABC'),
])
c.extend([
 ('waC4','wbC4',9,10,1,43,'bABC'),
])
c.extend([
 ('waC3','wb78',9,10,177,190,'bABC'),
])
c.extend([
 ('wb19','wc19',9,10,1,72,'bABC'),
])
c.extend([
 ('wc43','wd43',13,14,1,41,'bABC'),
])
c.extend([
 ('wd33','we33',11,12,1,6,'bABC'),
])
c.extend([
 ('bH8','saH4',8,8,3300,4200,'bABC'),
])
c.extend([
 ('wbC4','wcC4',10,11,1,7,'bABC'),
])
c.extend([
 ('wc19','wd19',10,12,1,29,'bABC'),
])
c.extend([
 ('wd19','we19',12,13,1,6,'bABC'),
])
c.extend([
 ('wa137','wb137',10,11,1,192,'bABC'),
])
c.extend([
 ('wd43','we43',14,15,1,32,'bABC'), ('saC5','waC5',9,9,460,470,'bABC'),
])
c.extend([
 ('waD1','wbD1',8,9,280,310,'bABC'),
])
c.extend([
 ('saH4','wa21',8,8,460,475,'bABC'),
])
c.extend([
 ('waA','wb202',11,12,1,225,'bABC'),
])
c.extend([
 ('waC5','wbC5',9,10,1,89,'bABC'),
])
c.extend([
 ('we43','wf43',15,16,1,22,'bABC'),
])
c.extend([
 ('wb137','wc137',11,11,1,201,'bABC'),
])
c.extend([
 ('naH1','waH1',8,8,500,599,'bABC'),
])
c.extend([
 ('wbC5','uc74',10,11,1,81,'bABC'), ('wa21','ub21',8,9,1,246,'bABC'),
])
c.extend([
 ('wbD1','uc37',9,10,351,361,'bABC'),
])
c.extend([
 ('wc55','ud55',11,11,1,167,'bABC'),
])
c.extend([
 ('wf43','ug43',16,17,1,17,'bABC'),
])
c.extend([
 ('ug43','ph43',17,17,1,7,'bABC'),
])
c.extend([
 ('uc74','pa74',11,11,1,120,'bABC'),
])
c.extend([
 ('ub21','pa21',9,9,1,355,'bABC'), ('wbD1','pa38',9,10,365,370,'bABC'), ('uc37','pa37',10,11,1,151,'bABC'), ('wc137','pa137',11,12,1,173,'bABC'),
])
c.extend([
 ('ph43','pi43',17,17,1,2,'bABC'),
])
c.extend([
 ('ud55','pa55',11,11,1,92,'bABC'),
])
c.extend([
 ('pa21','pb21',9,10,1,80,'bABC'),
])
c.extend([
 ('pa74','pb74',11,12,1,53,'bABC'),
])
c.extend([
 ('pa38','pb38',10,11,1,85,'bABC'),
])
c.extend([
 ('pb21','pc21',10,11,1,55,'bABC'),
])
c.extend([
 ('saC3','pa51',9,9,705,714,'bABC'),
])
c.extend([
 ('pa55','pb55',11,11,1,44,'bABC'), ('pa37','pb37',11,12,1,175,'bABC'), ('pa137','pb137',12,12,1,159,'bABC'),
])
c.extend([
 ('pb74','pc74',12,12,1,60,'bABC'),
])
c.extend([
 ('pc21','pd21',11,12,1,38,'bABC'),
])
c.extend([
 ('pb55','pc55',11,12,1,32,'bABC'),
])
c.extend([
 ('pc74','pd74',12,13,1,30,'bABC'),
])
c.extend([
 ('pd21','pe21',12,13,1,18,'bABC'),
])
c.extend([
 ('pc55','pd55',12,13,1,23,'bABC'),
])
c.extend([
 ('pd74','pe74',13,15,1,9,'bABC'),
])
c.extend([
 ('pb38','pc38',11,11,1,159,'bABC'),
])
c.extend([
 ('pb137','pc137',12,13,1,119,'bABC'), ('waA','pa205',11,11,440,452,'bABC'),
])
c.extend([
 ('pe74','pf74',15,16,1,10,'bABC'), ('pd55','pe55',13,14,1,7,'bABC'),
])
c.extend([
 ('pf74','pg74',16,17,1,5,'bABC'),
])
c.extend([
 ('pe55','pf55',14,15,1,2,'bABC'),
])
c.extend([
 ('pc137','pd137',13,14,1,115,'bABC'),
])
c.extend([
 ('pa51','pb51',9,10,1,270,'bABC'),
])
c.extend([
 ('pg74','ph74',17,17,1,7,'bABC'),
])
c.extend([
 ('pc38','pd38',11,12,1,129,'bABC'),
])
c.extend([
 ('ph74','fa74',17,17,1,2,'bABC'),
])
c.extend([
 ('wb78','pa78',10,10,1,366,'bABC'),
])
c.extend([
 ('wb80','pa80',10,10,1,381,'bABC'), ('wb49','pa49',10,10,1,439,'bABC'),
])
c.extend([
 ('pd137','fa137',14,14,1,67,'bABC'),
])
c.extend([
 ('pb51','fa51',10,10,1,316,'bABC'),
])
c.extend([
 ('fa74','pi74',17,17,1,2,'bABC'), ('pa78','pb78',10,11,1,135,'bABC'), ('pb37','pc37',12,12,1,280,'bABC'),
])
c.extend([
 ('fa137','pe137',14,15,1,40,'bABC'), ('pa80','pb80',10,11,1,156,'bABC'), ('pa49','fa49',10,10,1,239,'bABC'),
])
c.extend([
 ('saC4','pa85',9,9,1150,1160,'bABC'),
])
c.extend([
 ('pe137','pf137',15,16,1,65,'bABC'),
])
c.extend([
 ('pi74','pj74',17,17,1,2,'bABC'),
])
c.extend([
 ('pb78','pc78',11,12,1,80,'bABC'),
])
c.extend([
 ('pb80','fb80',11,11,1,151,'bABC'),
])
c.extend([
 ('pc78','pd78',12,13,1,17,'bABC'),
])
c.extend([
 ('pd38','fb38',12,12,1,252,'bABC'),
])
c.extend([
 ('pa205','fa205',11,11,1,349,'bABC'),
])
c.extend([
 ('pc37','pd37',12,13,1,210,'bABC'),
])
c.extend([
 ('fb80','pc80',11,12,1,117,'bABC'),
])
c.extend([
 ('fa51','pc51',10,11,1,228,'bABC'),
])
c.extend([
 ('naD1','fa44',8,8,400,560,'bABC'),
])
c.extend([
 ('fa49','pb49',10,11,1,239,'bABC'),
])
c.extend([
 ('pd37','fc37',13,13,1,320,'bABC'),
])
c.extend([
 ('fb38','pe38',12,13,1,180,'bABC'),
])
c.extend([
 ('pc80','pd80',12,13,1,97,'bABC'),
])
c.extend([
 ('saAM','fa193',9,9,400,490,'bABC'),
])
c.extend([
 ('pd80','pe80',13,14,1,11,'bABC'),
])
c.extend([
 ('pc51','fb51',11,11,1,333,'bABC'),
])
c.extend([
 ('pb49','fb49',11,11,1,382,'bABC'),
])
c.extend([
 ('pe38','fc38',13,13,1,258,'bABC'),
])
c.extend([
 ('waH1','fa9',8,8,490,495,'bABC'),
])
c.extend([
 ('wb202','fa202',12,12,1,677,'bABC'),
])
c.extend([
 ('fa205','pb205',11,12,1,309,'bABC'),
])
c.extend([
 ('fc37','pe37',13,14,1,177,'bABC'),
])
c.extend([
 ('fa44','pa44',8,9,1,460,'bABC'),
])
c.extend([
 ('waH1','fa7',8,8,523,524,'bABC'),
])
c.extend([
 ('fb49','pc49',11,12,1,337,'bABC'),
])
c.extend([
 ('fb51','pd51',11,12,1,222,'bABC'),
])
c.extend([
 ('fc38','pf38',13,14,1,177,'bABC'),
])
c.extend([
 ('pe37','fd37',14,14,1,402,'bABC'),
])
c.extend([
 ('fa9','pa009',8,9,1,408,'bABC'),
])
c.extend([
 ('fa202','pc202',12,13,1,347,'bABC'),
])
c.extend([
 ('pd51','fc51',12,12,1,285,'bABC'),
])
c.extend([
 ('pc49','fc49',12,12,1,505,'bABC'),
])
c.extend([
 ('fa7','pa007',8,9,1,394,'bABC'),
])
c.extend([
 ('waH1','fa6',8,8,524,525,'bABC'),
])
c.extend([
 ('pf38','fd38',14,14,1,452,'bABC'),
])
c.extend([
 ('pc202','fb202',13,13,1,340,'bABC'),
])
c.extend([
 ('fc51','pe51',12,13,1,173,'bABC'),
])
c.extend([
 ('fd37','pf37',14,15,1,276,'bABC'),
])
c.extend([
 ('fc49','pd49',12,13,1,379,'bABC'), ('pa009','fb009',9,9,1,505,'bABC'),
])
c.extend([
 ('pe51','fd51',13,13,1,195,'bABC'),
])
c.extend([
 ('pd49','fd49',13,13,1,174,'bABC'),
])
c.extend([
 ('fb202','pd202',13,14,1,150,'bABC'),
])
c.extend([
 ('fa6','pa006',8,9,1,435,'bABC'),
])
c.extend([
 ('pf37','fe37',15,15,1,682,'bABC'),
])
c.extend([
 ('fd51','pf51',13,14,1,123,'bABC'),
])
c.extend([
 ('fd38','pg38',14,15,1,273,'bABC'),
])
c.extend([
 ('fd49','pe49',13,14,1,99,'bABC'),
])
c.extend([
 ('pe49','pf49',14,15,1,50,'bABC'),
])
c.extend([
 ('pd202','fc202',14,14,1,368,'bABC'),
])
c.extend([
 ('pa007','fb007',9,9,1,492,'bABC'),
])
c.extend([
 ('pf49','pg49',15,16,1,24,'bABC'),
])
c.extend([
 ('pf51','fe51',14,14,1,261,'bABC'), ('pg38','ff38',15,15,1,782,'bABC'),
])
c.extend([
 ('fc202','pe202',14,15,1,186,'bABC'),
])
c.extend([
 ('pg49','ph49',16,17,1,6,'bABC'),
])
c.extend([
 ('ph49','pi49',17,17,1,2,'bABC'),
])
c.extend([
 ('pe202','fd202',15,15,1,94,'bABC'),
])
c.extend([
 ('fe37','pg37',15,16,1,434,'bABC'),
])
c.extend([
 ('fd202','pf202',15,16,1,20,'bABC'),
])
c.extend([
 ('pf202','pg202',16,17,1,6,'bABC'),
])
c.extend([
 ('ff38','ph38',15,16,1,489,'bABC'), ('fe51','pg51',14,15,1,221,'bABC'), ('fb007','pc007',9,10,1,392,'bABC'),
])
c.extend([
 ('fb009','pc009',9,10,1,406,'bABC'),
])
c.extend([
 ('pg37','ff37',16,16,1,442,'bABC'),
])
c.extend([
 ('fa193','pb193',9,10,1,411,'bABC'),
])
c.extend([
 ('ph38','fg38',16,16,1,413,'bABC'),
])
c.extend([
 ('pg51','ff51',15,15,1,465,'bABC'), ('pc007','fc007',10,10,1,819,'bABC'), ('pc009','fc009',10,10,1,777,'bABC'),
])
c.extend([
 ('pb193','fb193',10,10,1,1347,'bABC'),
])
c.extend([
 ('ff37','ph37',16,16,1,261,'bABC'),
])
c.extend([
 ('ff51','ph51',15,16,1,265,'bABC'),
])
c.extend([
 ('fg38','pi38',16,16,1,238,'bABC'),
])
c.extend([
 ('ph51','fg51',16,16,1,241,'bABC'),
])
c.extend([
 ('fc009','pd009',10,11,1,703,'bABC'),
])
c.extend([
 ('fc007','pd007',10,11,1,713,'bABC'),
])
c.extend([
 ('fg51','pi51',16,16,1,190,'bABC'),
])
c.extend([
 ('ph37','pi37',16,17,1,188,'bABC'),
])
c.extend([
 ('pa006','pb006',9,10,1,723,'bABC'),
])
c.extend([
 ('saAM','pb191',9,10,795,797,'bABC'),
])
c.extend([
 ('pa85','pb85',9,10,1,635,'bABC'),
])
c.extend([
 ('pi38','pj38',16,17,1,167,'bABC'),
])
c.extend([
 ('pi51','pj51',16,17,1,102,'bABC'),
])
# These numerical leaves have been checked outside sub273. A parent may supersede
# an already accepted child, so take their union. The archived .open stays unchanged.
direct=['six29_xx','six37_bulk37d14','six38_bulk38d14']
direct.extend(["six37_core37d13","six38_core38d13","six51_bulk51d13"])
direct.extend(["six37_core37d12","six38_core38d12"])
direct.extend(["six37_core37d11","six38_core38d11"])
direct.extend(["six51_focusA51d13"])
direct.extend(["six51_foc51d13"])
direct.extend(["six51_focusC51d13","six51_focusD51d13","six51_focusE51d13","six51_focusF51d13","six51_focusG51d13","six51_focusH51d13","six38_rem38d10"])
direct.extend(["six37_core37d10","six38_core38d10"])
direct.extend(["six37_end37d10","six38_end38d10"])
direct.extend(["six37_side37d9","six38_side38d9"])
direct.extend(["six37_pick137d10","six37_pick237d10","six37_pick637d10","six37_solo37d10","six38_pick138d10"])
direct.extend(["six63_topd8","six8_topd8"])
direct.extend(["six85_topd8","six194_topd8"])
groves=['va205']
groves.extend(["va008"])
groves.extend(["va085","vb205"])
groves.extend(["vd205","vb008"])
groves.extend(["vb007","vb085"])
groves.extend(["vc085"])
groves.extend(["vb009"])
groves.extend(["vc008"])
groves.extend(["vd007"])
groves.extend(["vd009"])
groves.extend(["vb193"])
groves.extend(["ve007"])
direct.extend(["six29_deep160000_d15","six29_pgd14","six29_pgd13","six29_wide12","six29_wide10","six29_atlaslong9"])
groves.extend(["ve009"])
groves.extend(["vf007"])
groves.extend(["vd008"])
groves.extend(["vf009"])
groves.extend(["vc193"])
groves.extend(["vh007"])
groves.extend(["va018","ve008"])
groves.extend(["vg009"])
groves.extend(["vd193"])
groves.extend(["vi009"])
groves.extend(["vi007","va017"])
groves.extend(["vb018"])
groves.extend(["vj007","vj009"])
groves.extend(["vk007","vk009","vb017"])
groves.extend(["ve193"])
groves.extend(["vc018"])
groves.extend(["va030","va031"])
groves.extend(["vf193","va015"])
groves.extend(["vc017"])
groves.extend(["va044","va052"])
groves.extend(["vd017"])
groves.extend(["vg008"])
groves.extend(["vg193"])
groves.extend(["vb031"])
groves.extend(["vi193"])
groves.extend(["vh193"])
groves.extend(["vj193"])
groves.extend(["vb030"])
groves.extend(["vb044"])
groves.extend(["vc031"])
groves.extend(["vk193"])
groves.extend(["vc030"])
groves.extend(["va005"])
groves.extend(["va020"])
groves.extend(["va036"])
groves.extend(["vb005","va046"])
groves.extend(["vh008"])
groves.extend(["ga063"])
groves.extend(["vb015"])
groves.extend(["vb020","ga052"])
groves.extend(["va003"])
groves.extend(["vc005"])
groves.extend(["gb063"])
groves.extend(["vd005"])
groves.extend(["vi008","va035"])
groves.extend(["vc020"])
groves.extend(["vb003"])
groves.extend(["gb052"])
groves.extend(["vd020"])
groves.extend(["vb046"])
groves.extend(["vj008"])
groves.extend(["ve020","vc003","vb036"])
groves.extend(["vc046"])
groves.extend(["gc194"])
groves.extend(["vc015"])
groves.extend(["gc052","vk008"])
groves.extend(["vc036","vb035"])
groves.extend(["vd003"])
groves.extend(["vl008"])
groves.extend(["vd046"])
groves.extend(["ga191"])
groves.extend(["gd194"])
groves.extend(["gb191","vc035"])
direct.extend(["six29_focus9a2","six29_focus9a0","six29_focus9a1"])
groves.extend(["ga029"])
groves.extend(["vd015"])
groves.extend(["ga076"])
groves.extend(["vd036"])
groves.extend(["ga039"])
groves.extend(["focus2x029","ve036"])
groves.extend(["ga006"])
direct.extend(["six29_focus10a5","six29_focus10a1"])
groves.extend(["ga004"])
groves.extend(["gb029","ga041"])
groves.extend(["gb039"])
groves.extend(["vf036","gb076"])
groves.extend(["gc191"])
groves.extend(["gb004"])
groves.extend(["gb006"])
groves.extend(["gc039","gc004"])
groves.extend(["ga011","gc076"])
groves.extend(["ga016"])
groves.extend(["gb041"])
groves.extend(["gb011"])
groves.extend(["gc006"])
groves.extend(["ga045","ga000"])
groves.extend(["gb016"])
groves.extend(["gd006"])
groves.extend(["ga002"])
groves.extend(["ga010","ga012"])
groves.extend(["ga013"])
groves.extend(["gc011","gc041"])
groves.extend(["ga001","gc063"])
groves.extend(["gc029"])
groves.extend(["ga027"])
groves.extend(["plainQ"])
groves.extend(["ga024"])
groves.extend(["gd011"])
groves.extend(["gb013"])
groves.extend(["gb012","ga040","gc063r"])
groves.extend(["gb000","trail029"])
groves.extend(["ga024r"])
groves.extend(["ge011"])
groves.extend(["gb002","ga028","ga025","gb001","gb010"])
groves.extend(["gc013","gd041"])
groves.extend(["gb045","ga026","gb024"])
groves.extend(["gb027"])
direct.extend(['six29_atlasD11'])
groves.extend(["gc010","gb040"])
groves.extend(["gb025"])
groves.extend(["gc000","gd191"])
groves.extend(["gd063"])
groves.extend(["gc012"])
groves.extend(["gc001"])
groves.extend(["gb026","gd029"])
groves.extend(["gc027"])
groves.extend(["ge041"])
groves.extend(["gd027","gc045"])
groves.extend(["gb028"])
pin_groups=['pin29D10','pin29Wide8']
groves.extend(["gc002"])
groves.extend(["gd000"])
groves.extend(["gd012"])
groves.extend(["gd010","gc026","ge063"])
groves.extend(["ge000"])
groves.extend(["ge012"])
groves.extend(["gc025"])
groves.extend(["gd045"])
groves.extend(["gd001"])
groves.extend(["gc024"])
groves.extend(["gr041"])
groves.extend(["gc028"])
groves.extend(["ge010"])
groves.extend(["gf063"])
groves.extend(["ge191"])
groves.extend(["gf010","gf041","gd002","gc040"])
groves.extend(["gd028"])
groves.extend(["gd026"])
groves.extend(["gd025"])
groves.extend(["gg041"])
groves.extend(["gd024"])
groves.extend(["ge002","hard40d11"])
groves.extend(["ge026","ge001"])
def result_lines(path):
    # Windows denies reads of the first byte during the short append lock.
    import time
    for trial in range(30):
        try:return path.read_text().splitlines()
        except PermissionError:
            if trial==29:raise
            time.sleep(.1)
groves.extend(["hard40d12"])
groves.extend(["gf026","hard40d13","hard40d14"])
groves.extend(["hard40d15"])
groves.extend(["ge025"])
groves.extend(["gd040","ge040"])
groves.extend(["arm40d13"])
groves.extend(["gf191"])
groves.extend(["ge029","gg001"])
groves.extend(["gf002","gh191"])
groves.extend(["gf001"])
groves.extend(["gg002","gg191","ge024"])
groves.extend(["gf029","gf040"])
groves.extend(["gf024"])
groves.extend(["gg024","gg029","gg040"])
groves.extend(["gh024","gh029"])
def direct_keys(artifacts=True):
    out={}
    from pincover273 import run as pin_key
    for name in pin_groups:
        key=pin_key(name,False)
        out.setdefault(key[0],{}).setdefault(len(key),set()).add(key)
    for n in direct:
        key,*rest=json.loads(Path(n+'.json').read_text())
        assert not rest[0] and 2<=len(key)<=18
        out.setdefault(key[0],{}).setdefault(len(key),set()).add(tuple(key))
    for task in groves:
        path=store/'rigid'/(task+'.verified')
        for s in result_lines(path):
            idx,key,up,grid,reps,gain,*tails=json.loads(s)
            assert up<=10**15 and len(key)<=18 and gain>=0 and (not artifacts or (path.parent/(task+'_'+str(idx)+'.gz')).exists())
            assert len(tails)<=1
            for tail in tails[0] if tails else [[]]:
                assert len(key)+len(tail)<=18
                out.setdefault(key[0],{}).setdefault(len(key)+len(tail),set()).add(tuple(key+tail))
    from transport273 import extra as transported
    transported(out,extensions)
    return out
def extensions(accepted,d):
    branch={key[:j] for i,choices in accepted.items() if i>d+1
                       for key in choices for j in range(d+1,i)}
    def left(key,depth):
        if key in accepted.get(len(key),()):return
        if key not in branch and len(key)>depth:
            yield key
            return
        from headscan273 import children
        rows=list(children(key))
        assert rows
        for child in rows:yield from left(child,depth)
    return left
def residual(name,d,k,accepted,expand=False,depth=None):
    left=extensions(accepted,d)
    with (store/(name+'.'+str(d)+'.open')).open() as f:
        for s in f:
            if not s.strip() or int(s.split(' ',1)[0])!=k:continue
            key=tuple(map(int,s.split()))
            assert len(key)==d+1
            if any(key[:i] in choices for i,choices in accepted.items()if i<=len(key)):continue
            missing=left(key,depth if depth is not None else d)
            if expand:yield from missing
            elif next(missing,None) is not None:yield key
def compute(extra=(),trim=True):
    active={k:(p,d,v) for p,d,i,j in roots for k,v in counter(p,d).items() if i<=k<j}
    summary=[];cmd=[]
    for part,row in [(0,x)for x in a]+[(1,x)for x in b]+[(2,x)for x in c]+list(extra):
        prev,name,d,stop,lo,hi,*more=row
        src=more[0] if more else 'bP10'
        same=more[1] if part and len(more)>1 else (d==stop)
        path=Path(name+'.log')
        if not path.exists()or not (store/f'{name}.{stop}.open').exists():continue
        old=counter(prev,d);new=counter(name,stop)
        use={k for k,v in old.items()if lo<=(v if part else k)<hi}
        assert set(new)<=use
        if name=='saAM':
            # Other bmA heads already have their own continuation.
            assert {191,193}.issubset(use)
            use={191,193}
            new=Counter({k:v for k,v in new.items()if k in use})
        if name=='h122':
            # 127 was already continued through f127, g127 and h127.
            use.remove(127)
            new=Counter({k:v for k,v in new.items()if k!=127})
        assert use and all(active.get(k)==(prev,d,old[k])for k in use),(name,sorted(use-set(active)))
        records=re.findall(name+r" solve depth (\d+) rows (\d+) passed (\d+) left (\d+) heads left (\d+) nodes",path.read_text())
        assert records and int(records[-1][0])==stop
        gross=counter(name,stop)
        assert int(records[-1][3])==sum(gross.values())and int(records[-1][4])==len(gross)
        for k in use:
            if k not in new:del active[k]
            else:active[k]=(name,stop,new[k])
        span=f'{lo}–{hi-1}' if not part else f'[{lo}, {hi})'
        rows=sum(int(r[1])for r in records)
        summary.append((prev,name,span,stop,rows,sum(new.values()),len(use),len(new)))
        if part:line=f'python sub273.py replay {prev} {name} {src} {d} {stop} {lo} {hi}'
        else:line=f'python mixrun273.py replay {prev} {name} {src} {d} {stop} --r0 {lo} --r1 {hi}'
        if same:line+=' --same'
        cmd.append(line)
    if trim:
        for k,accepted in direct_keys().items():
            if k not in active:continue
            name,d,count=active[k]
            if not accepted:continue
            n=sum(1 for _ in residual(name,d,k,accepted))
            assert n<=count
            if n:active[k]=name,d,n
            else:del active[k]
    return active,summary,cmd

def show(extra=()):
    data,summary,cmd=compute(extra)
    print('closed',303-len(data),'remain',len(data),'keys',sum(v for _,_,v in data.values()))
    if '--table' in sys.argv:
        for row in summary:print('|',' | '.join(map(str,row)),'|')
        print('~~~');print(*cmd,sep='\n');print('~~~')
    if '--small' in sys.argv:
        print(sorted([(v,k,name,d)for k,(name,d,v)in data.items()])[:18])
    if '--states'in sys.argv:
        for p in sorted(set(x[0]for x in data.values())):
            print(p,sorted(k for k,v in data.items() if v[0]==p))
    if '--raw'in sys.argv:print(json.dumps(data))
if __name__=='__main__':show()

