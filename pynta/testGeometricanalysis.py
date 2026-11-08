import unittest
import os
from pynta.geometricanalysis import *
from ase.calculators.emt import EMT
from ase.optimize import BFGS
import ase.build

class UtilsTest(unittest.TestCase):

    def test_validate_TSs(self):
        fpath = os.path.abspath(os.path.dirname(__file__))
        path = os.path.join(os.path.split(fpath)[0],"pynta/testing_data/Ru0001_fischer_tropsch_3_17_25")
        metal = "Ru"
        facet = "hcp0001" 
        slab = read(os.path.join(path,"slab.xyz"))
        cas = SlabAdsorptionSites(slab, facet,allow_6fold=False,composition_effect=False,
                                    label_sites=True,
                                    surrogate_metal=metal)
        sites = cas.get_sites()
        site_adjacency = cas.get_neighbor_site_list()
        nslab = len(slab)
        
        TS_validity_info = {
            "TS0": {'7': {'TS_direct_Validation': False,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': False,
                        'Struct Validation': False,
                        'Reaction_Bond_Freq_Alignments': [],
                        'Fixed_Bond_Freq_Alignments': []},
                        '4': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': True,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.6054655655874224],
                        'Fixed_Bond_Freq_Alignments': []},
                        '12': {'TS_direct_Validation': False,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': False,
                        'Struct Validation': False,
                        'Reaction_Bond_Freq_Alignments': [],
                        'Fixed_Bond_Freq_Alignments': []}},
            "TS1": {'16': {'TS_direct_Validation': False,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': True,
                        'Struct Validation': False,
                        'Reaction_Bond_Freq_Alignments': [],
                        'Fixed_Bond_Freq_Alignments': [0.0004011191923396565]},
                        '15': {'TS_direct_Validation': False,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': False,
                        'Struct Validation': False,
                        'Reaction_Bond_Freq_Alignments': [],
                        'Fixed_Bond_Freq_Alignments': [0.02641687927751324]}},
            "TS2": {'32': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.8473309424384454],
                        'Fixed_Bond_Freq_Alignments': []},
                        '11': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.8218665842173611],
                        'Fixed_Bond_Freq_Alignments': []},
                        '43': {'TS_direct_Validation': True,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.8234500929569966],
                        'Fixed_Bond_Freq_Alignments': []},
                        '30': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.7688821381186464],
                        'Fixed_Bond_Freq_Alignments': []},
                        '24': {'TS_direct_Validation': True,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': True,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.8067875444858257],
                        'Fixed_Bond_Freq_Alignments': []}},
            "TS3": {'7': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.2484202179981068],
                        'Fixed_Bond_Freq_Alignments': []},
                        '17': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.3796370901292356],
                        'Fixed_Bond_Freq_Alignments': []},
                        '8': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.3548122556612303],
                        'Fixed_Bond_Freq_Alignments': []},
                        '21': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.3698630271814236],
                        'Fixed_Bond_Freq_Alignments': []},
                        '15': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.2477085030996564],
                        'Fixed_Bond_Freq_Alignments': []}},
            "TS4": {'42': {'TS_direct_Validation': True,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.4554481860192272],
                        'Fixed_Bond_Freq_Alignments': [0.12136624398406007, 0.09561929043013818]},
                        '43': {'TS_direct_Validation': False,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': False,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': False,
                        'Reaction_Bond_Freq_Alignments': [1.4257954665625219],
                        'Fixed_Bond_Freq_Alignments': [0.14269965286488415]},
                        '3': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.4590543117857138],
                        'Fixed_Bond_Freq_Alignments': [0.11833677641318387, 0.030997114172687728]},
                        '25': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.470616000880534],
                        'Fixed_Bond_Freq_Alignments': [0.1207371992866134, 0.03249574605521225]}},
            "TS5": {'72': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.421390166953647],
                        'Fixed_Bond_Freq_Alignments': [0.015783428455632034, 0.00840738433202082]},
                        '15': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.1741071180394884],
                        'Fixed_Bond_Freq_Alignments': [0.011518741599512008, 0.007804679966367412]}},
            "TS6": {'26': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.4142967571020177],
                        'Fixed_Bond_Freq_Alignments': []},
                        '43': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.3884285183096006],
                        'Fixed_Bond_Freq_Alignments': []},
                        '24': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.409901667686973],
                        'Fixed_Bond_Freq_Alignments': []},
                        '15': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.3915426547240624],
                        'Fixed_Bond_Freq_Alignments': []}},
            "TS7": {'35': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.1804322145170234],
                        'Fixed_Bond_Freq_Alignments': [0.010483410822070865]},
                        '28': {'TS_direct_Validation': True,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.1920321332950428],
                        'Fixed_Bond_Freq_Alignments': [0.009435523245986956]},
                        '26': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.162791425658376],
                        'Fixed_Bond_Freq_Alignments': [0.02338692106152805]},
                        '38': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.2099540903945893],
                        'Fixed_Bond_Freq_Alignments': [0.02357475310063674]},
                        '41': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.110859846141294],
                        'Fixed_Bond_Freq_Alignments': [0.020166313304517784]},
                        '23': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.1100793551612895],
                        'Fixed_Bond_Freq_Alignments': [0.019922582795366517]}},
            "TS8": {'7': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.2413903233174124],
                        'Fixed_Bond_Freq_Alignments': [0.0016274151505202283]},
                        '17': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.3861293664677008],
                        'Fixed_Bond_Freq_Alignments': [0.004615807093614022]},
                        '8': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.3619785979012422],
                        'Fixed_Bond_Freq_Alignments': [0.00659421851244933]},
                        '15': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.3541093874644805],
                        'Fixed_Bond_Freq_Alignments': [0.003523273406869469]}},
            "TS9": {'29': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.4457658321498816],
                        'Fixed_Bond_Freq_Alignments': [0.005793905908329171, 0.006511039351622696]},
                        '42': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.3979836193349982],
                        'Fixed_Bond_Freq_Alignments': [0.021466773334758122, 0.004144020905301214]},
                        '24': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.4093000394047364],
                        'Fixed_Bond_Freq_Alignments': [0.016674241832334645, 0.002737764448153519]},
                        '15': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.417803754604817],
                        'Fixed_Bond_Freq_Alignments': [0.0014904488997673146, 0.004334957824155862]}},
            "TS10": {'34': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.1003523391002172],
                        'Fixed_Bond_Freq_Alignments': [0.015214551479349553,
                        0.007144680251621327,
                        0.00019156917662438433]},
                        '27': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.0895299597682113],
                        'Fixed_Bond_Freq_Alignments': [0.004981383504414277,
                        0.010800196847219085,
                        0.0016168509017941961]},
                        '37': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.093051653872931],
                        'Fixed_Bond_Freq_Alignments': [0.005421070978831363,
                        0.01261753473702085,
                        0.006495259232328167]},
                        '5': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.075817257820945],
                        'Fixed_Bond_Freq_Alignments': [0.0009532723178593844,
                        0.002215275128005234,
                        0.0011100538790219591]},
                        '25': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [2.097675117312388],
                        'Fixed_Bond_Freq_Alignments': [0.006491773517352466,
                        0.004713902604607065,
                        0.020438385363716657]}},
            "TS11": {'4': {'TS_direct_Validation': True,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': True,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.417791028694695],
                        'Fixed_Bond_Freq_Alignments': [0.0066097396560676445, 0.007203613136941064]},
                        '12': {'TS_direct_Validation': True,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': True,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.1939649004077477],
                        'Fixed_Bond_Freq_Alignments': [0.009526620539268362, 0.006573768258952263]},
                        '13': {'TS_direct_Validation': False,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': False,
                        'Reaction_Bond_Freq_Alignments': [],
                        'Fixed_Bond_Freq_Alignments': [0.004815406006209853, 0.005538113716028893]}},
            "TS12": {'21': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [0.9811213227200932],
                        'Fixed_Bond_Freq_Alignments': [0.023278564959236525,
                        0.0067492146705570855,
                        0.006323116692603631,
                        0.07346921280295021]},
                        '31': {'TS_direct_Validation': False,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': False,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': False,
                        'Struct Validation': False,
                        'Reaction_Bond_Freq_Alignments': [],
                        'Fixed_Bond_Freq_Alignments': []},
                        '30': {'TS_direct_Validation': False,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': False,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': True,
                        'Struct Validation': False,
                        'Reaction_Bond_Freq_Alignments': [],
                        'Fixed_Bond_Freq_Alignments': []},
                        '15': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [0.9678409433232904],
                        'Fixed_Bond_Freq_Alignments': [0.006783761674584638,
                        0.02064869967640026,
                        0.006548153460631201,
                        0.07113170655055934]},
                        '25': {'TS_direct_Validation': False,
                        'IRC_Validation': False,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': True,
                        'Short_IRC': True,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [0.004200026370585516],
                        'Fixed_Bond_Freq_Alignments': [0.00011329795236941775,
                        0.0020208078556483433,
                        0.0006511736175107141,
                        0.00023733157794192383]}},
            "TS13": {'9': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.7075747758868607],
                        'Fixed_Bond_Freq_Alignments': [0.0263945245464553,
                        0.014471118933792236,
                        0.004697753638410552,
                        0.007292518995883311]},
                        '11': {'TS_direct_Validation': True,
                        'IRC_Validation': True,
                        'One_Endpoint_Valid': True,
                        'IRC_Endpoints_Match': False,
                        'Short_IRC': False,
                        'Struct Validation': True,
                        'Reaction_Bond_Freq_Alignments': [1.7333306982874477],
                        'Fixed_Bond_Freq_Alignments': [0.012347070632397511,
                        0.0055180657935720735,
                        0.007841807455232858,
                        0.01785043964455666]}}
        }
        
        TS_validity = {
            "TS0": {'7': False, '4': True, '12': False},
            "TS1": {'16': False, '15': False},
            "TS2": {'32': True, '11': True, '43': True, '30': True, '24': True},
            "TS3": {'7': True, '17': True, '8': True, '21': True, '15': True},
            "TS4": {'42': False, '43': False, '3': True, '25': True},
            "TS5": {'72': True, '15': True},
            "TS6": {'26': True, '43': True, '24': True, '15': True},
            "TS7": {'35': True, '28': True, '26': True, '38': True, '41': True, '23': True},
            "TS8": {'7': True, '17': True, '8': True, '15': True},
            "TS9": {'29': True, '42': True, '24': True, '15': True},
            "TS10": {'34': True, '27': True, '37': True, '5': True, '25': True},
            "TS11": {'4': True, '12': True, '13': True},
            "TS12": {'21': True, '31': False, '30': False, '15': True, '25': False},
            "TS13": {'9': True, '11': True},
        }
        
        for ts in TS_validity.keys():
            valid_dict,valid_info = validate_TS_configs(os.path.join(path,ts),sites,site_adjacency,nslab)
            self.assertEqual(valid_dict,TS_validity[ts])
            for ind in TS_validity_info[ts]:
                for k in TS_validity_info[ts][ind].keys():
                    if "Bond_Freq_Alignments" in k:
                        benchmark = sorted(TS_validity_info[ts][ind][k])
                        calculated = sorted(valid_info[ind][k])
                        for i in range(len(benchmark)):
                            self.assertAlmostEqual(benchmark[i],calculated[i])
                    else:
                        self.assertEqual(TS_validity_info[ts][ind][k],valid_info[ind][k])

class AtomBondTest(unittest.TestCase):

    def setUp(self):
        self.slab = ase.build.fcc111("Cu",(3,3,3),vacuum=10.0)
        self.slab.set_constraint(FixAtoms(indices=list(range(9)))) #bottom layer
        self.nslab = len(self.slab)
        self.top_layer = list(range(18,27))
        self.OH = self.slab.copy() #upright OH in an fcc site
        ase.build.add_adsorbate(self.OH,"O",1.2,"fcc")
        ase.build.add_adsorbate(self.OH,"H",2.2,"fcc")
        self.OplusH = self.slab.copy() #O and H in fcc sites 4.4 A apart
        ase.build.add_adsorbate(self.OplusH,"O",1.2,"fcc")
        ase.build.add_adsorbate(self.OplusH,"H",0.9,"fcc",offset=(1,1))

    def test_atoms_to_atom_bond_mol(self):
        mol = atoms_to_atom_bond_mol(self.OH)
        self.assertEqual(len(mol.atoms),len(self.OH))
        self.assertEqual([a.element.symbol for a in mol.atoms],self.OH.get_chemical_symbols())
        self.assertTrue(all(bd.is_single() for bd in mol.get_all_edges()))
        O = mol.atoms[self.nslab]
        H = mol.atoms[self.nslab+1]
        self.assertEqual(sorted(a.element.symbol for a in O.bonds.keys()),["Cu","Cu","Cu","H"])
        self.assertEqual(list(H.bonds.keys()),[O])
        #periodic images are bonded, a top layer atom without an adsorbate has 6 in plane and 3 subsurface neighbors
        free_top = [i for i in self.top_layer if not mol.has_bond(mol.atoms[i],O)]
        for i in free_top:
            self.assertEqual(len(mol.atoms[i].bonds),9)

    def test_atom_bond_cutoffs_and_valence(self):
        #explicit cutoffs: covalent radii sum + 0.6 A, except metal-C (+0.42) and metal-N (+0.45)
        self.assertAlmostEqual(get_atom_bond_cutoff("Cu","Cu"),2*covalent_radii[29]+0.6)
        self.assertAlmostEqual(get_atom_bond_cutoff("O","Cu"),covalent_radii[8]+covalent_radii[29]+0.6)
        self.assertAlmostEqual(get_atom_bond_cutoff("Cu","C"),covalent_radii[6]+covalent_radii[29]+0.42)
        self.assertAlmostEqual(get_atom_bond_cutoff("N","Cu"),covalent_radii[7]+covalent_radii[29]+0.45)
        self.assertAlmostEqual(get_atom_bond_cutoff("C","H"),covalent_radii[6]+covalent_radii[1]+0.6)
        top = self.slab.positions[22]
        #a C 0.3 A above the radii sum over a top atom is bonded to it, 0.5 A above it is not
        for extra,bonded in [(0.3,True),(0.5,False)]:
            a = self.slab.copy()
            a += Atoms("C",positions=[top+[0,0,covalent_radii[6]+covalent_radii[29]+extra]])
            self.assertEqual((22,self.nslab) in get_atom_bond_graph_bonds(a),bonded)
        #an H bonded to a C has no metal bonds, however close (an agostic CH3 hydrogen), a lone H keeps them
        a = self.slab.copy()
        a += Atoms("CH",positions=[top+[0,0,1.95],top+[0.9,0.3,1.95-1.1*0.5]])
        b = get_atom_bond_graph_bonds(a)
        H = self.nslab+1
        self.assertIn((self.nslab,H),b)
        self.assertTrue(a.get_distance(22,H) < get_atom_bond_cutoff("Cu","H"))
        self.assertFalse(any(H in p and min(p) < self.nslab for p in b))
        self.assertIn((22,self.nslab),b)
        #water fills O's valence with its H, so it is bonded to the surface by a van der Waals bond, within the vdW
        #cutoff (radii sum + 0.68 A, past the 0.6 A of a covalent metal-O bond), and its H are not
        self.assertAlmostEqual(get_atom_bond_cutoff("O","Cu",vdw=True),covalent_radii[8]+covalent_radii[29]+0.68)
        O = self.nslab
        for extra,bonded in [(0.3,True),(0.65,True),(0.75,False)]:
            w = self.slab.copy()
            z = covalent_radii[8]+covalent_radii[29]+extra
            w += Atoms("OHH",positions=[top+[0,0,z],top+[0.76,0,z+0.6],top+[-0.76,0,z+0.6]])
            b = get_atom_bond_graph_bonds(w)
            self.assertEqual([p for p in b if O in p],[(22,O),(O,O+1),(O,O+2)] if bonded else [(O,O+1),(O,O+2)])
            if bonded:
                mol = atoms_to_atom_bond_mol(w)
                self.assertEqual(mol.get_bond(mol.atoms[22],mol.atoms[O]).order,0) #vdW
                self.assertTrue(mol.get_bond(mol.atoms[O],mol.atoms[O+1]).is_single())
        #the saturated C of a CH3O bonded through its O gets no van der Waals bond, however close
        m = self.slab.copy()
        m += Atoms("OCHHH",positions=[top+[0,0,1.9],top+[1.6,0,2.2],top+[2.3,0,3.0],top+[1.6,1.0,1.8],top+[1.6,-1.0,1.8]])
        self.assertTrue(m.get_distance(22,O+1) < get_atom_bond_cutoff("C","Cu",vdw=True))
        self.assertFalse(any(O+1 in p and min(p) < O for p in get_atom_bond_graph_bonds(m)))
        #a saturated atom with lone pairs gets its van der Waals bond even when its adsorbate is bonded elsewhere (the N of
        #an NH2CH2O bonded through its O)
        am = self.slab.copy()
        Npos = self.slab.positions[24]+[0,0,covalent_radii[7]+covalent_radii[29]+0.3]
        am += Atoms("OCNHHHH",positions=[top+[0,0,1.9],Npos+[-1.0,0,0.9],Npos,Npos+[0.5,0.8,0.3],Npos+[0.5,-0.8,0.3],
                                          Npos+[-1.0,0.9,1.4],Npos+[-1.0,-0.9,1.4]])
        b = get_atom_bond_graph_bonds(am)
        self.assertIn((22,O),b)
        self.assertIn((24,O+2),b)
        mol = atoms_to_atom_bond_mol(am)
        self.assertEqual(mol.get_bond(mol.atoms[24],mol.atoms[O+2]).order,0)
        mol = atoms_to_atom_bond_mol(self.OH) #OH has a free valence: covalent bonds to its hollow site
        self.assertEqual(len(mol.atoms[self.nslab].bonds),4)
        self.assertTrue(all(bd.order > 0 for bd in mol.atoms[self.nslab].bonds.values()))

    def test_atom_bond_cutoff_margin(self):
        #a C 0.03 A past its cutoff over a top atom is a borderline contact: not bonded, but the structure matches the
        #Molecule with the bond (and the one without it), a C 0.2 A past it matches only the Molecule without it
        top = self.slab.positions[22]
        cut = get_atom_bond_cutoff("Cu","C")
        def place(extra):
            a = self.slab.copy()
            a += Atoms("C",positions=[top+[0,0,cut+extra]])
            return a
        bonded_mol = atoms_to_atom_bond_mol(place(-0.3))
        free_mol = atoms_to_atom_bond_mol(place(1.0))
        near,far = place(0.03),place(0.2)
        self.assertEqual(get_atom_bond_borderline_bonds(near),[(22,self.nslab)])
        self.assertEqual(get_atom_bond_borderline_bonds(far),[])
        self.assertEqual(get_atom_bond_borderline_bonds(near,margin=0.0),[])
        self.assertNotIn((22,self.nslab),get_atom_bond_graph_bonds(near))
        self.assertTrue(atoms_match_atom_bond_mol(near,bonded_mol))
        self.assertTrue(atoms_match_atom_bond_mol(near,free_mol))
        self.assertFalse(atoms_match_atom_bond_mol(near,bonded_mol,margin=0.0))
        self.assertFalse(atoms_match_atom_bond_mol(far,bonded_mol))
        self.assertTrue(atoms_match_atom_bond_mol(far,free_mol))
        #mapped comparisons leave the borderline contact out with a margin
        identity = {i:i for i in range(len(near))}
        self.assertEqual(get_atom_bond_mismatches(near,bonded_mol,identity),([(22,self.nslab)],[]))
        self.assertEqual(get_atom_bond_mismatches(near,bonded_mol,identity,margin=0.05),([],[]))
        self.assertEqual(get_atom_bond_mismatches(far,bonded_mol,identity,margin=0.05),([(22,self.nslab)],[]))

    def test_resolve_atom_bond_mol_bond_orders(self):
        #the adsorbate bonds get the orders Pynta's site based Molecules would have, each metal bond the site bond's order
        O = self.slab.copy()
        ase.build.add_adsorbate(O,"O",1.2,"fcc")
        CO = self.slab.copy()
        ase.build.add_adsorbate(CO,"C",1.3,"fcc")
        ase.build.add_adsorbate(CO,"O",2.45,"fcc")
        for atoms,orders,types in [(O,{("Cu","O"):"D"},{"O":"O2d"}),
                                   (CO,{("C","Cu"):"D",("C","O"):"D"},{"C":"Cdd","O":"O2d"}),
                                   (self.OH,{("Cu","O"):"S",("H","O"):"S"},{"O":"O2s","H":"H0"})]:
            mol = atoms_to_atom_bond_mol(atoms)
            ads_bonds = [bd for bd in mol.get_all_edges() if bd.atom1.element.symbol in nonmetal_symbols or bd.atom2.element.symbol in nonmetal_symbols]
            for bd in ads_bonds:
                self.assertEqual(bd.get_order_str(),orders[tuple(sorted((bd.atom1.element.symbol,bd.atom2.element.symbol)))])
            for a in mol.atoms:
                if a.element.symbol in types:
                    self.assertEqual(a.atomtype.label,types[a.element.symbol])
                else:
                    self.assertEqual(a.atomtype.label,"Cu")
            self.assertTrue(all(bd.is_single() for bd in mol.get_all_edges() if bd.atom1.element.symbol == bd.atom2.element.symbol == "Cu"))
            #only the orders differ from the plain single bond Molecule
            plain = atoms_to_atom_bond_mol(atoms,bond_orders=False)
            self.assertTrue(all(bd.is_single() for bd in plain.get_all_edges()))
            self.assertEqual(get_atom_bond_mol_bonds(plain),get_atom_bond_mol_bonds(mol))
            self.assertTrue(get_atom_bond_connectivity_mol(mol).is_isomorphic(plain,save_order=True))
        #a lone gas phase atom keeps its valence as radicals
        gas = self.slab.copy()
        gas.extend(Atoms("O",positions=[[0.0,0.0,25.0]]))
        self.assertEqual(atoms_to_atom_bond_mol(gas).atoms[-1].radical_electrons,2)

    def test_get_atom_bond_slab_map_identity(self):
        mol = atoms_to_atom_bond_mol(self.OH)
        mol_slab_map = get_atom_bond_slab_map(mol,self.OH)
        self.assertEqual(len(mol_slab_map),len(self.OH))
        self.assertEqual(get_atom_bond_slab_map_cost(mol,self.OH,atoms_to_atom_bond_mol(self.OH),mol_slab_map)[:3],(0,0,0))

    def test_get_atom_bond_slab_map_symmetry(self):
        #the 2D graph can't distinguish the top and bottom layers, the fixed bottom layer should not be used
        mol = atoms_to_atom_bond_mol(self.OH)
        mol_slab_map = get_atom_bond_slab_map(mol,self.slab)
        self.assertEqual(len(mol_slab_map),self.nslab)
        O = self.nslab
        surf_inds = [mol_slab_map[i] for i in get_atom_bond_mol_neighbors(mol)[O] if i in mol_slab_map]
        self.assertEqual(len(surf_inds),3)
        self.assertTrue(all(i in self.top_layer for i in surf_inds))

    def test_get_atom_bond_slab_map_prefers_top(self):
        #O in an fcc site on top and in the symmetry equivalent site on the bottom, the bottom O is shifted slightly toward
        #where it would hop so the bottom has the shorter formed bond distance, the top O should still be the one that hops
        n = self.nslab
        slab_mol = atoms_to_atom_bond_mol(self.slab)
        Otop = self.slab.copy()
        ase.build.add_adsorbate(Otop,"O",1.2,"fcc")
        top_nbrs = sorted(get_atom_bond_mol_neighbors(atoms_to_atom_bond_mol(Otop))[n])
        zs = self.slab.positions[:,2]
        top_layer = set(np.where(zs > zs.max()-0.1)[0])
        bottom_layer = set(np.where(zs < zs.min()+0.1)[0])
        flip = [aut for aut in get_atom_bond_automorphisms(slab_mol) if all(aut[i] in bottom_layer for i in top_layer)][0]
        bottom_nbrs = sorted(flip[i] for i in top_nbrs)
        p0 = self.slab.positions[bottom_nbrs[0]]
        bottom_pos = (p0 + get_mic_vectors(self.slab,p0,self.slab.positions[bottom_nbrs])).mean(axis=0) - np.array([0.0,0.0,1.2])
        start = Otop.copy()
        start.extend(Atoms("O",positions=[bottom_pos]))
        target = self.slab.copy() #top O hops to the neighboring hcp site
        ase.build.add_adsorbate(target,"O",1.2,"hcp")
        target.extend(Atoms("O",positions=[bottom_pos]))
        mol = atoms_to_atom_bond_mol(target)
        new_nbr = [j for j in get_atom_bond_mol_neighbors(mol)[n] if j not in top_nbrs][0]
        v = get_mic_vectors(start,start.positions[n+1],[start.positions[flip[new_nbr]]])[0]
        v[2] = 0.0
        start.positions[n+1] += 0.3*v/np.linalg.norm(v)
        start_mol = atoms_to_atom_bond_mol(start)
        self.assertEqual(sorted(get_atom_bond_mol_neighbors(start_mol)[n+1]),bottom_nbrs)
        mol_slab_map = get_atom_bond_slab_map(mol,start,start_mol)
        start_nbrs = get_atom_bond_mol_neighbors(start_mol)
        mol_nbrs = get_atom_bond_mol_neighbors(mol)
        hopping = [m for m in (n,n+1) if sorted(mol_slab_map[j] for j in mol_nbrs[m]) != sorted(start_nbrs[mol_slab_map[m]])]
        self.assertEqual([mol_slab_map[m] for m in hopping],[n])
        self.assertGreater(start.positions[n,2],get_slab_mid_plane(start))

    def test_get_added_atom_position_upper_side(self):
        #three atoms of a hollow site with a downward away vector: placed below the plane unless upper_side
        a = 2.55
        atoms = Atoms("Cu3",positions=[[0.0,0.0,10.0],[a,0.0,10.0],[a/2,a*np.sqrt(3)/2,10.0]],cell=[20.0,20.0,20.0],pbc=False)
        pos = get_added_atom_position(atoms,"O",[0,1,2],[2.0,2.0,2.0],away_vector=[0.0,0.0,-1.0])
        self.assertLess(pos[2],10.0)
        pos = get_added_atom_position(atoms,"O",[0,1,2],[2.0,2.0,2.0],away_vector=[0.0,0.0,-1.0],upper_side=True)
        self.assertGreater(pos[2],10.0)
        for i in range(3):
            self.assertAlmostEqual(np.linalg.norm(pos-atoms.positions[i]),2.0,delta=0.01)

    def test_get_atom_bond_3D_initial_guess_flags_below_slab(self):
        #forcing an O to bond to bottom layer atoms (via mol_slab_map) should be flagged
        n = self.nslab
        zs = self.slab.positions[:,2]
        bottom = sorted(np.where(zs < zs.min()+0.1)[0])[:1]
        b = self.slab.positions[bottom[0]]
        target = self.slab.copy()
        target.extend(Atoms("O",positions=[b - np.array([0.0,0.0,1.8])]))
        mol = atoms_to_atom_bond_mol(target)
        self.assertEqual(sorted(get_atom_bond_mol_neighbors(mol)[n]),bottom)
        with self.assertLogs(level="WARNING") as logs:
            atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,self.slab,mol_slab_map={i:i for i in range(n)})
        self.assertEqual(atoms.info["placed_below_slab"],[mol_to_atoms_map[n]])
        self.assertTrue(any("below the slab" in m for m in logs.output))
        #normal adsorption is not flagged
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(atoms_to_atom_bond_mol(self.OH),self.slab)
        self.assertNotIn("placed_below_slab",atoms.info)
        #the guess keeps the slab's periodicity through writing and reading (an empty info list used to corrupt the extxyz header)
        import tempfile
        from ase.io import write, read
        slab = self.slab.copy()
        slab.pbc = (True,True,False)
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(atoms_to_atom_bond_mol(self.OH),slab)
        with tempfile.NamedTemporaryFile(suffix=".xyz") as f:
            write(f.name,atoms)
            self.assertEqual(list(read(f.name).pbc),[True,True,False])

    def test_get_atom_bond_3D_initial_guess_adsorption(self):
        mol = atoms_to_atom_bond_mol(self.OH)
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,self.slab)
        atom_bond_potentials = potentials["atom_bond_potentials"]
        atom_repulsion_potentials = potentials["atom_repulsion_potentials"]
        nonbonded_repulsion = potentials["nonbonded_repulsion"]
        self.assertEqual(len(atoms),len(mol.atoms))
        self.assertEqual(atoms.get_chemical_symbols()[:self.nslab],self.slab.get_chemical_symbols())
        self.assertEqual(sorted(atoms.get_chemical_symbols()[self.nslab:]),["H","O"])
        self.assertTrue(np.allclose(atoms.positions[:self.nslab],self.slab.positions))
        self.assertEqual(atoms.constraints[0].get_indices().tolist(),list(range(9)))
        self.assertEqual(len(atom_bond_potentials),4) #3 O-Cu, 1 O-H
        self.assertEqual(len(atom_repulsion_potentials),0)
        for p in atom_bond_potentials:
            self.assertTrue(p["ind1"] >= self.nslab or p["ind2"] >= self.nslab)
            self.assertAlmostEqual(atoms.get_distance(p["ind1"],p["ind2"],mic=True),p["deq"],delta=0.1)
        Oind = mol_to_atoms_map[self.nslab]
        self.assertGreater(atoms.positions[Oind,2],np.max(self.slab.positions[:,2]))
        self.assertEqual(get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map),([],[]))

    def test_get_atom_bond_3D_initial_guess_dissociation(self):
        mol = atoms_to_atom_bond_mol(self.OplusH)
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,self.OH)
        atom_bond_potentials = potentials["atom_bond_potentials"]
        atom_repulsion_potentials = potentials["atom_repulsion_potentials"]
        nonbonded_repulsion = potentials["nonbonded_repulsion"]
        #the H is moved rather than removed and readded
        self.assertEqual(len(atoms),len(self.OH))
        Oind = mol_to_atoms_map[self.nslab]
        Hind = mol_to_atoms_map[self.nslab+1]
        self.assertEqual((Oind,Hind),(self.nslab,self.nslab+1))
        self.assertTrue(np.allclose(atoms.positions[:self.nslab+1],self.OH.positions[:self.nslab+1]))
        self.assertEqual(len(atom_bond_potentials),3)
        for p in atom_bond_potentials:
            self.assertEqual(sorted(atoms[[p["ind1"],p["ind2"]]].get_chemical_symbols()),["Cu","H"])
            self.assertIn(Hind,(p["ind1"],p["ind2"]))
        self.assertEqual(len(atom_repulsion_potentials),1)
        p = atom_repulsion_potentials[0]
        self.assertEqual(sorted((p["ind1"],p["ind2"])),[Oind,Hind])
        self.assertAlmostEqual(p["dmin"],covalent_radii[8]+covalent_radii[1]+0.7)
        #the nonbonded repulsion excludes exactly the bonds in mol and is not active in the initial guess
        self.assertEqual(len(nonbonded_repulsion["bonded_pairs"]),len(mol.get_all_edges()))
        self.assertNotIn(sorted([Oind,Hind]),nonbonded_repulsion["bonded_pairs"])
        self.assertEqual(get_energy_forces_nonbonded_repulsion(atoms,**nonbonded_repulsion)[0],0.0)
        #every bond kept from the slab gets a retention potential that is not active in the initial guess
        retention = potentials["atom_retention_potentials"]
        self.assertEqual(len(retention),len(mol.get_all_edges())-len(atom_bond_potentials))
        self.assertEqual(get_energy_forces_atom_retention(atoms,retention)[0],0.0)
        self.assertEqual(get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map),([],[]))

    def test_get_atom_bond_3D_initial_guess_relocation(self):
        #O hopping from an fcc site to the neighboring hcp site keeps 2 of its 3 Cu neighbors, so most of its bonds
        #change and it should be repositioned at the hcp site rather than left for the potentials to move
        Ofcc = self.slab.copy()
        ase.build.add_adsorbate(Ofcc,"O",1.2,"fcc")
        Ohcp = self.slab.copy()
        ase.build.add_adsorbate(Ohcp,"O",1.2,"hcp")
        mol = atoms_to_atom_bond_mol(Ohcp)
        O = self.nslab
        fcc_nbrs = get_atom_bond_mol_neighbors(atoms_to_atom_bond_mol(Ofcc))[O]
        hcp_nbrs = get_atom_bond_mol_neighbors(mol)[O]
        self.assertEqual(len(fcc_nbrs & hcp_nbrs),2)
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,Ofcc)
        self.assertEqual(len(atoms),self.nslab+1)
        self.assertEqual(mol_to_atoms_map[O],O) #moved, not removed and readded
        self.assertGreater(np.linalg.norm(atoms.positions[O]-Ofcc.positions[O]),1.0)
        self.assertEqual(get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map),([],[]))
        for p in potentials["atom_bond_potentials"]:
            self.assertAlmostEqual(atoms.get_distance(p["ind1"],p["ind2"],mic=True),p["deq"],delta=0.05)

    def test_get_neighbor_image_sets(self):
        #two atoms on opposite sides of a periodic boundary can only both be bonded to using their nearby images
        atoms = Atoms("Cu2",positions=[[0.2,1.0,1.0],[4.8,1.0,1.0]],cell=[5.0,5.0,10.0],pbc=[True,True,False])
        sets = get_neighbor_image_sets(atoms,[0,1],[2.5,2.5])
        self.assertTrue(any(np.allclose(ps[1],[-0.2,1.0,1.0]) for ps in sets))
        pos = get_added_atom_position(atoms,"Cu",[0,1],[2.5,2.5])
        for i in (0,1):
            self.assertAlmostEqual(np.linalg.norm(get_mic_vectors(atoms,pos,[atoms.positions[i]])[0]),2.5,delta=0.01)

    def test_get_atom_bond_3D_initial_guess_desorption(self):
        mol = atoms_to_atom_bond_mol(self.slab)
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,self.OH)
        atom_bond_potentials = potentials["atom_bond_potentials"]
        atom_repulsion_potentials = potentials["atom_repulsion_potentials"]
        nonbonded_repulsion = potentials["nonbonded_repulsion"]
        self.assertEqual(len(atoms),self.nslab)
        self.assertTrue(np.allclose(atoms.positions,self.slab.positions))
        self.assertEqual(atom_bond_potentials,[])
        self.assertEqual(atom_repulsion_potentials,[])

    def test_get_atom_bond_3D_initial_guess_gas_fragment(self):
        gas = self.slab.copy()
        gas.extend(Atoms("H2",positions=[[0.0,0.0,20.0],[0.0,0.0,20.74]]))
        mol = atoms_to_atom_bond_mol(gas)
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,self.slab)
        atom_bond_potentials = potentials["atom_bond_potentials"]
        atom_repulsion_potentials = potentials["atom_repulsion_potentials"]
        nonbonded_repulsion = potentials["nonbonded_repulsion"]
        self.assertEqual(len(atoms),self.nslab+2)
        self.assertEqual(len(atom_bond_potentials),1)
        self.assertTrue(np.all(atoms.positions[self.nslab:,2] > np.max(self.slab.positions[:,2])+2.0))
        self.assertEqual(get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map),([],[]))

    def test_get_atom_bond_3D_initial_guess_fragment_conformer(self):
        #CH3O bonded through O to a hollow site and gas phase CH2O are placed as RDKit conformers: sensible C-H bonds and
        #angles, no H-H contacts, and the CH3O O bonded to the surface
        n = self.nslab
        ch3o = self.slab.copy()
        ase.build.add_adsorbate(ch3o,"O",1.3,"fcc")
        o = ch3o.positions[-1]
        ch3o.extend(Atoms("CH3",positions=[o+[0,0,1.43],o+[1.03,0,1.79],o+[-0.51,0.89,1.79],o+[-0.51,-0.89,1.79]]))
        ch2o = self.slab.copy()
        ch2o.extend(Atoms("COH2",positions=[[0,0,15.0],[1.21,0,15.0],[-0.58,0.94,15.0],[-0.58,-0.94,15.0]]))
        for target,H_C in ((ch3o,3),(ch2o,2)):
            mol = atoms_to_atom_bond_mol(target)
            C = [k for k in range(n,len(mol.atoms)) if mol.atoms[k].element.symbol == "C"][0]
            Hs = [k for k in range(n,len(mol.atoms)) if mol.atoms[k].element.symbol == "H"]
            atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,self.slab)
            self.assertEqual(get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map),([],[]))
            c,hs = mol_to_atoms_map[C],[mol_to_atoms_map[k] for k in Hs]
            self.assertEqual(len(hs),H_C)
            for h in hs:
                self.assertAlmostEqual(atoms.get_distance(c,h,mic=True),1.1,delta=0.05)
            for h1,h2 in itertools.combinations(hs,2):
                self.assertGreater(atoms.get_distance(h1,h2,mic=True),1.6)
                self.assertGreater(atoms.get_angle(h1,c,h2,mic=True),100.0)
            self.assertTrue(np.all(atoms.positions[n:,2] > np.max(self.slab.positions[:,2])))
        #the conformer of the fragment on its own: bonds to atoms outside it are radical electrons
        mol = atoms_to_atom_bond_mol(ch3o)
        conf = get_atom_bond_fragment_conformer(mol,list(range(n,n+5)))
        self.assertEqual(conf.shape,(5,3))
        self.assertAlmostEqual(np.linalg.norm(conf[0]-conf[1]),1.4,delta=0.1)

    def test_optimize_atom_bond_3D_initial_guess(self):
        OplusH_near = self.slab.copy() #O and H in neighboring fcc sites
        ase.build.add_adsorbate(OplusH_near,"O",1.2,"fcc")
        ase.build.add_adsorbate(OplusH_near,"H",0.9,"fcc",offset=(1,0))
        mol = atoms_to_atom_bond_mol(OplusH_near)
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,self.OH)
        atom_bond_potentials = potentials["atom_bond_potentials"]
        atom_repulsion_potentials = potentials["atom_repulsion_potentials"]
        nonbonded_repulsion = potentials["nonbonded_repulsion"]
        #lift the H so the optimization has to reform its bonds to the surface
        Hind = mol_to_atoms_map[self.nslab+1]
        atoms.positions[Hind,2] += 1.0
        init_positions = atoms.positions.copy()
        self.assertNotEqual(get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map),([],[]))
        opt,Espring = optimize_atom_bond_3D_initial_guess(atoms,potentials,software=EMT(),fmax=0.05,steps=500)
        self.assertTrue(np.allclose(atoms.positions,init_positions)) #input not modified
        self.assertTrue(np.allclose(opt.positions[:9],init_positions[:9])) #fixed bottom layer
        self.assertGreaterEqual(Espring,0.0)
        self.assertEqual(get_atom_bond_mismatches(opt,mol,mol_to_atoms_map),([],[]))

    @unittest.skipUnless(os.environ.get("MACE_MH1_MODEL_PATH"),"set MACE_MH1_MODEL_PATH to the mace-mh-1.model file to run")
    def test_optimize_atom_bond_3D_initial_guess_mace(self):
        #O2 dissociation on Pt(111) with MACE MH-1
        slab = ase.build.fcc111("Pt",(3,3,4),a=3.97,vacuum=10.0)
        slab.set_constraint(FixAtoms(indices=list(range(18)))) #bottom two layers
        nslab = len(slab)
        O2 = slab.copy() #upright O2 in an fcc site
        ase.build.add_adsorbate(O2,"O",1.2,"fcc")
        ase.build.add_adsorbate(O2,"O",2.5,"fcc")
        twoO = slab.copy() #O in neighboring fcc sites
        ase.build.add_adsorbate(twoO,"O",1.2,"fcc")
        ase.build.add_adsorbate(twoO,"O",1.2,"fcc",offset=(1,0))
        mol = atoms_to_atom_bond_mol(twoO)
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,O2)
        atom_bond_potentials = potentials["atom_bond_potentials"]
        atom_repulsion_potentials = potentials["atom_repulsion_potentials"]
        nonbonded_repulsion = potentials["nonbonded_repulsion"]
        self.assertEqual(len(atoms),nslab+2)
        self.assertEqual(len(atom_repulsion_potentials),1) #O-O
        software_kwargs = {"model_paths": os.environ["MACE_MH1_MODEL_PATH"], "device": "cpu", "default_dtype": "float64",
                           "dispersion": True, "head": "oc20_usemppbe"}
        opt,Espring = optimize_atom_bond_3D_initial_guess(atoms,potentials,software="MACECalculator",
                                                          software_kwargs=software_kwargs,fmax=0.05,steps=300)
        self.assertLess(np.max(np.linalg.norm(opt.get_forces(),axis=1)),0.05)
        self.assertEqual(get_atom_bond_mismatches(opt,mol,mol_to_atoms_map),([],[]))

class AtomBondRoundTripTest(unittest.TestCase):
    """
    3D target -> 2D atom-bond Molecule -> initial guess from a different 3D start -> spring optimization -> free
    relaxation should recover the target (same bonding, energy and positions)
    """

    def round_trip(self,target,start,calc,initial_map=None,fmax=0.02):
        mol = atoms_to_atom_bond_mol(target)
        atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,start,initial_map=initial_map)
        opt,Espring = optimize_atom_bond_3D_initial_guess(atoms,potentials,software=calc,fmax=fmax,steps=500)
        final = opt.copy()
        final.set_constraint(opt.constraints)
        final.calc = calc
        BFGS(final,logfile=None).run(fmax=fmax,steps=500)
        order = [mol_to_atoms_map[i] for i in range(len(target))]
        dev = np.linalg.norm(get_mic_vectors(target,np.zeros(3),final.positions[order]-target.positions),axis=1)
        return get_atom_bond_mismatches(final,mol,mol_to_atoms_map),final.get_potential_energy()-target.get_potential_energy(),dev.max()

    def relax_emt(self,atoms):
        atoms = atoms.copy()
        atoms.set_constraint(FixAtoms(indices=list(range(9)))) #bottom layer
        atoms.calc = EMT()
        BFGS(atoms,logfile=None).run(fmax=0.02,steps=500)
        return atoms

    def adsorbed(self,*adsorbates):
        atoms = ase.build.fcc111("Cu",(3,3,3),vacuum=10.0)
        for sym,height,site in adsorbates:
            ase.build.add_adsorbate(atoms,sym,height,site)
        return atoms

    def test_round_trip_adsorption(self):
        start = self.relax_emt(self.adsorbed())
        target = self.relax_emt(self.adsorbed(("O",1.2,"fcc"),("H",2.2,"fcc")))
        mismatches,dE,max_dev = self.round_trip(target,start,EMT())
        self.assertEqual(mismatches,([],[]))
        self.assertAlmostEqual(dE,0.0,delta=0.01)
        self.assertLess(max_dev,0.1)

    def test_round_trip_site_hop(self):
        #O moving to the neighboring hollow changes 2 of its 3 bonds so it is repositioned in the initial guess
        start = self.relax_emt(self.adsorbed(("O",1.2,"fcc")))
        target = self.relax_emt(self.adsorbed(("O",1.2,"hcp")))
        mismatches,dE,max_dev = self.round_trip(target,start,EMT())
        self.assertEqual(mismatches,([],[]))
        self.assertAlmostEqual(dE,0.0,delta=0.01)
        self.assertLess(max_dev,0.1)

    def test_round_trip_adatom_hop_pinned(self):
        #a metal adatom changes the metal framework, pinning the unchanged fixed layer gives the right mapping
        start = self.relax_emt(self.adsorbed(("Cu",2.0,"fcc")))
        target = self.relax_emt(self.adsorbed(("Cu",2.0,"hcp")))
        mismatches,dE,max_dev = self.round_trip(target,start,EMT(),initial_map={i:i for i in range(9)})
        self.assertEqual(mismatches,([],[]))
        self.assertAlmostEqual(dE,0.0,delta=0.01)
        self.assertLess(max_dev,0.1)

    def test_round_trip_adatom_hop_unpinned(self):
        #on a single metal slab the metal framework changes, the frameworks match with the adatom left out
        #(the full graph incomplete isomorphism alone finds a scrambled mapping here)
        start = self.relax_emt(self.adsorbed(("Cu",2.0,"fcc")))
        target = self.relax_emt(self.adsorbed(("Cu",2.0,"hcp")))
        mismatches,dE,max_dev = self.round_trip(target,start,EMT())
        self.assertEqual(mismatches,([],[]))
        self.assertAlmostEqual(dE,0.0,delta=0.01)
        self.assertLess(max_dev,0.1)

    def test_round_trip_adatom_adsorption_and_removal(self):
        #metal frameworks differing by one added or removed metal atom
        slab = self.relax_emt(self.adsorbed())
        adatom = self.relax_emt(self.adsorbed(("Cu",2.0,"fcc")))
        for name,target,start in [("adsorption",adatom,slab),("removal",slab,adatom)]:
            with self.subTest(name):
                mismatches,dE,max_dev = self.round_trip(target,start,EMT())
                self.assertEqual(mismatches,([],[]))
                self.assertAlmostEqual(dE,0.0,delta=0.01)
                self.assertLess(max_dev,0.1)

    def test_get_atom_bond_framework_maps_one_atom_moved(self):
        #Pt35 moving on Pt(211): the frameworks only match with Pt35 left out of both, the unpinned mapping
        #should then be at least as good as the one with the fixed layers pinned
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),"testing_data","Pt211_Pt_diffusion")
        mol = atoms_to_atom_bond_mol(read(os.path.join(path,"Pt35_diffused_to_O.xyz")))
        for start_file in ["O_step_edge.xyz","slab.xyz"]:
            with self.subTest(start=start_file):
                start = read(os.path.join(path,start_file))
                start_mol = atoms_to_atom_bond_mol(start)
                framework_maps = get_atom_bond_framework_maps(mol,start_mol)
                self.assertGreater(len(framework_maps),0)
                self.assertTrue(all(35 not in fm and len(fm) == 35 for fm in framework_maps))
                unpinned = get_atom_bond_slab_map(mol,start,start_mol)
                pinned = get_atom_bond_slab_map(mol,start,start_mol,initial_map={i:i for i in range(18)})
                self.assertLessEqual(get_atom_bond_slab_map_cost(mol,start,start_mol,unpinned),
                                     get_atom_bond_slab_map_cost(mol,start,start_mol,pinned))

    @unittest.skipUnless(os.environ.get("MACE_MH1_MODEL_PATH"),"set MACE_MH1_MODEL_PATH to the mace-mh-1.model file to run")
    def test_round_trip_Pt211_Pt_diffusion_mace(self):
        #a step edge Pt atom (35) diffusing to bond an O at the step edge of Pt(211), MACE MH-1 minima,
        #rebuilt both from the O adsorbed structure and from the clean slab without pins
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),"testing_data","Pt211_Pt_diffusion")
        target = read(os.path.join(path,"Pt35_diffused_to_O.xyz"))
        calc = to_ase_software("MACECalculator",{"model_paths": os.environ["MACE_MH1_MODEL_PATH"], "device": "cpu",
                                                 "default_dtype": "float64", "dispersion": True, "head": "oc20_usemppbe"})
        for start_file in ["O_step_edge.xyz","slab.xyz"]:
            with self.subTest(start=start_file):
                #without pins the mapping can be a symmetry equivalent copy, so only bonding and energy are compared
                start = read(os.path.join(path,start_file))
                mismatches,dE,max_dev = self.round_trip(target,start,calc,fmax=0.05)
                self.assertEqual(mismatches,([],[]))
                self.assertAlmostEqual(dE,0.0,delta=0.01)
        with self.subTest(start="O_step_edge.xyz pinned"):
            #with the fixed layers pinned the mapping is the identity, so positions are compared too
            start = read(os.path.join(path,"O_step_edge.xyz"))
            mismatches,dE,max_dev = self.round_trip(target,start,calc,initial_map={i:i for i in range(18)},fmax=0.05)
            self.assertEqual(mismatches,([],[]))
            self.assertAlmostEqual(dE,0.0,delta=0.01)
            self.assertLess(max_dev,0.25)

    def test_restructured_initial_guesses(self):
        #cases from the benchmark in benchmarks/atom_bond_restructuring that used to give wrong initial guesses:
        #a vacancy-adatom pair on Co(0001) (the mapping preferred moving a different atom by height alone) and
        #a Pt adatom carrying O on Pt(211) (the adatom was placed bonded to a spread out set of periodic images)
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),"testing_data")
        cases = [("restructuring/Co0001_O_vacancy_adatom.xyz","restructuring/Co0001_O_base.xyz"),
                 ("restructuring/Pt211_O_adatom_carrying_O.xyz","Pt211_Pt_diffusion/O_step_edge.xyz")]
        for target_file,base_file in cases:
            with self.subTest(target=target_file):
                target = read(os.path.join(path,target_file))
                mol = atoms_to_atom_bond_mol(target)
                atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,read(os.path.join(path,base_file)))
                self.assertEqual(get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map),([],[]))

    def test_multi_atom_initial_guesses(self):
        #restructurings changing two or three metal atoms (from benchmarks/atom_bond_restructuring_2): an adatom dimer on
        #Pt(111) where the mapping needing the fewest bond changes cannot be realized in 3D, two step atoms detaching on
        #Pd(211) onto the lower terrace, and a missing row on Ag(110) (three atoms removed, slow without the framework match)
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),"testing_data","restructuring")
        cases = [("Pt111_O_adatom_dimer.xyz","Pt111_O_base.xyz",2),("Pd211_C_step_atoms_detached.xyz","Pd211_C_base.xyz",2),
                 ("Ag110_O_missing_row.xyz","Ag110_O_base.xyz",3)]
        for target_file,base_file,nchanged in cases:
            with self.subTest(target=target_file):
                target = read(os.path.join(path,target_file)); base = read(os.path.join(path,base_file))
                mol = atoms_to_atom_bond_mol(target); base_mol = atoms_to_atom_bond_mol(base)
                framework_maps = get_atom_bond_framework_maps(mol,base_mol)
                self.assertGreater(len(framework_maps),0)
                nmetal = min(len([a for a in t if a.symbol not in nonmetal_symbols]) for t in (target,base))
                self.assertEqual(len(framework_maps[0]),nmetal-(nchanged if len(target) == len(base) else 0))
                atoms,potentials,mol_to_atoms_map = get_atom_bond_3D_initial_guess(mol,base)
                self.assertEqual(get_atom_bond_mismatches(atoms,mol,mol_to_atoms_map),([],[]))

    def test_get_guard_rail_potentials(self):
        atoms = Atoms("Cu3",positions=[[0.0,0.0,0.0],[2.5,0.0,0.0],[6.0,0.0,0.0]],cell=[20.0,20.0,20.0])
        potentials = {"atom_bond_potentials":[{"ind1":0,"ind2":1,"k":100.0,"deq":2.6},{"ind1":1,"ind2":2,"k":100.0,"deq":2.6}],
                      "atom_repulsion_potentials":[{"ind1":0,"ind2":2,"k":100.0,"dmin":3.34}],"atom_retention_potentials":[],
                      "nonbonded_repulsion":{"k":1.0,"bonded_pairs":[[0,1],[1,2]]}}
        dmax = 2*covalent_radii[29]+0.4
        guard = get_guard_rail_potentials(atoms,potentials)
        self.assertEqual(guard["atom_bond_potentials"],[])
        self.assertEqual([(p["ind1"],p["ind2"]) for p in guard["atom_retention_potentials"]],[(0,1),(1,2)])
        self.assertTrue(all(abs(p["dmax"]-dmax) < 1e-12 for p in guard["atom_retention_potentials"]))
        self.assertEqual(guard["atom_repulsion_potentials"],potentials["atom_repulsion_potentials"])
        #only the bond already within bonding distance (0-1 at 2.5 A) becomes a guard rail, 1-2 (3.5 A) is still pulled
        partial = get_guard_rail_potentials(atoms,potentials,only_formed=True)
        self.assertEqual([(p["ind1"],p["ind2"]) for p in partial["atom_bond_potentials"]],[(1,2)])
        self.assertEqual([(p["ind1"],p["ind2"]) for p in partial["atom_retention_potentials"]],[(0,1)])
        self.assertEqual(len(potentials["atom_bond_potentials"]),2) #input not modified

    @unittest.skipUnless(os.environ.get("MACE_MH1_MODEL_PATH"),"set MACE_MH1_MODEL_PATH to the mace-mh-1.model file to run")
    def test_round_trip_shallow_minimum_mace(self):
        #a Ni adatom next to CO on Ni(111): the initial guess is already close to this shallow MACE-MH-1 minimum, pulling
        #the new bonds to their estimated lengths used to push it out so the free relaxation let the CO hop away
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),"testing_data","restructuring")
        target = read(os.path.join(path,"Ni111_CO_adatom.xyz"))
        start = read(os.path.join(path,"Ni111_CO_base.xyz"))
        calc = to_ase_software("MACECalculator",{"model_paths": os.environ["MACE_MH1_MODEL_PATH"], "device": "cpu",
                                                 "default_dtype": "float64", "dispersion": True, "head": "oc20_usemppbe"})
        mismatches,dE,max_dev = self.round_trip(target,start,calc,fmax=0.05)
        self.assertEqual(mismatches,([],[]))
        self.assertAlmostEqual(dE,0.0,delta=0.01)

if __name__ == '__main__':
    unittest.main()