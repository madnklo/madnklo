#
# Generic classes for the sector implementation in subtraction schemes
#
import copy
import sys
import os


import commons.generic_sectors as generic_sectors
import madgraph.various.misc as misc
import madgraph.core.diagram_generation as diagram_generation
import madgraph.fks.fks_common as fks_common
import madgraph.integrator.vectors as vectors
import logging
from collections import defaultdict

#gl
import madgraph.interface.madgraph_interface as interface
import madgraph.iolibs.file_writers as writers
import madgraph.core.contributions as contributions
import dipole_current
import factors_and_cuts
import recoiler_function
import colored_partons
import glob
pjoin = os.path.join
from madgraph.iolibs.files import cp, ln, mv

import madgraph.iolibs.export_v4 as export_v4
import madgraph.iolibs.export_ME7 as export_ME7
#import madgraph.iolibs.template_files.subtraction.subtraction_schemes.torino.sectors_for_RR as sectors_for_RR
#GIOVANNI
import stat

class MadEvent7Error(Exception):
    pass


logger = logging.getLogger('madgraph')


def get_user_dir():
    """Name of the process output directory being written (set by do_output)."""
    if not interface.user_dir_name:
        raise MadEvent7Error('The name of the output directory is not known '
                             '(madgraph_interface.user_dir_name is empty).')
    return interface.user_dir_name[0]


def glob_one(pattern, description):
    """Return the match of a glob pattern expected to identify one path.
    Raise a clear error if nothing matches; if several paths match, take the
    first one in alphabetical order and warn."""
    matches = sorted(glob.glob(pattern))
    if not matches:
        raise MadEvent7Error('Could not find the %s: no match for %s (cwd: %s)'
                             % (description, pattern, os.getcwd()))
    if len(matches) > 1:
        logger.warning('Several matches for the %s (%s); using %s'
                       % (description, ', '.join(matches), matches[0]))
    return matches[0]


def is_FII_mapping(mapping):
    """True if the sector mapping (abc) is FII: emitter b and recoiler c
    both in the initial state"""
    return mapping is not None and mapping[1] <= 2 and mapping[2] <= 2


def get_sector_wgt(q, p_sector):
    """ the sector function sigma_ij of the Torino paper (eq. 2.13-2.14)
     without the normalisation.
     - q is the total momentum of the incoming particles
     - p_sector is a list of the momenta of the particles defining the sector
    """
    s = q.square()
    s_ij = 2 * p_sector[0].dot(p_sector[1])
    s_qi = 2 * p_sector[0].dot(q)
    s_qj = 2 * p_sector[1].dot(q)
    e_i = s_qi / s
    e_j = s_qj / s
    w_ij = s * s_ij / s_qi / s_qj
    # logger.info('s : ' + str(s) + '; ' + 'q : ' + str(q))
    # logger.info('BBB - s_ij : ' + str(s_ij))
    # logger.info('BBB - s_qi : ' + str(s_qi))
    # logger.info('BBB - s_qj : ' + str(s_qj))
    # logger.info('BBB - e_i : ' + str(e_i))
    # logger.info('BBB - w_ij : ' + str(w_ij))

    return 1 / e_i / w_ij


def get_sector_wgt_S(q, p_sector):
    """ the soft sector function sigma_ij of the Torino paper (eq. 2.15left)
     without the normalisation.
     - q is the total momentum of the incoming particles
     - p_sector is a list of the momenta of the particles defining the sector
    """
    s = q.square()
    s_ij = 2 * p_sector[0].dot(p_sector[1])
    s_qi = 2 * p_sector[0].dot(q)
    s_qj = 2 * p_sector[1].dot(q)
    w_ij = s * s_ij / s_qi / s_qj
    # logger.info('BBB - S s_ij : ' + str(s_ij))
    # logger.info('BBB - S s_qi : ' + str(s_qi))
    # logger.info('BBB - S s_qj : ' + str(s_qj))
    # logger.info('BBB - S w_ij : ' + str(w_ij))
    return 1 / w_ij


def get_sector_wgt_C(q, p_sector):
    """ the collinear sector function sigma_ij of the Torino paper (eq. 2.15right)
     without the normalisation.
     - q is the total momentum of the incoming particles
     - p_sector is a list of the momenta of the particles defining the sector
    """
    s = q.square()
    # s_ij = 2 * p_sector[0].dot(p_sector[1])
    # s_qj = 2 * p_sector[1].dot(q)
    s_qi = 2 * p_sector[0].dot(q)
    e_i = s_qi / s
    # e_j = s_qj / s
    # logger.info('BBB - C s_ij : ' + str(s_ij))
    # logger.info('BBB - C s_qj : ' + str(s_qj))
    # logger.info('BBB - C e_j : ' + str(e_j))
    # logger.info('BBB - C s_qi : ' + str(s_qi))
    # logger.info('BBB - C e_i : ' + str(e_i))
    return 1. / e_i


def get_sector_wgt_CS(q, p_sector):
    """ the soft-collinear sector function sigma_ij of the Torino paper (eq. 2.15right)
     without the normalisation.
     - q is the total momentum of the incoming particles
     - p_sector is a list of the momenta of the particles defining the sector
     This function just returns 1
    """
    return 1


class Sector(generic_sectors.GenericSector):
    """ Class implementing a particular sector, with attributes identifying it and methods
    for its evaluation."""


    def __init__(self, leg_numbers, **opts):
        super(Sector, self).__init__(**opts)
        self.leg_numbers = leg_numbers


    def __call__(self, PS_point, PDGs, counterterm_index=-1, input_mapping_index=-1, sector_type=0):
        """ Given a kinematic configuration (PS_point is a *dict* here) and flavors of external states, returns the sector weight (float)
        from this sector function.
        Notice that the sectoring function will be called for both the real(s) event and *also* with the reduced
        kinematics of the counterevent, in which case it may be necessary to know which counterterm this reduced
        kinematics comes from, so that the counterterm_index is specified (not the full counterterm, because
        this function should eventually be coded at low-level and do minimal logic, so please do all the logic
        the sector generator function. -1 for the counterterm_index implies no counterterm.
        The flavor mapping is set to None if a local counterterm is considered, and to the corresponding input
        mapping index if an integrated counterterm is considered.
        The sector_type variable determines if the standard (0) / soft (1) / collinear (2) / soft-collinear(3)
        sector function is called
        """

        q = PS_point[1] + PS_point[2]

        p_sector = [PS_point[l] for l in self.leg_numbers]
        # print('p_sector : ' + str(self.leg_numbers))
        # print('Sector list : ' + str(self.all_sector_list))

        if sector_type == 0:
            # standard sector function
            # sigma_ij
            sector_weight = get_sector_wgt(q, p_sector)
            # add sigma_ji if j is final
            if self.leg_numbers[1] > 2:
                sector_weight += get_sector_wgt(q, [p_sector[1],p_sector[0]])
            # now normalise it
            norm = 0.
            for (ii, jj) in self.all_sector_list:
                #print('AAA - ii : ' + str(ii) + '; ' + 'jj : ' + str(jj))
                # ii runs over final state particles only
                if ii <=2:
                    raise MadEvent7Error('WARNING, sector index ii cannot be %s' % ii)
                p_ii = PS_point[ii]
                p_jj = PS_point[jj]
                # logger.info('AAA - p_ii : ' + str(ii) + '; ' + str(p_ii))
                # logger.info('AAA - p_jj : ' + str(jj) + '; ' + str(p_jj))
                if jj > 2:
                    norm += get_sector_wgt(q, [p_ii, p_jj]) + get_sector_wgt(q, [p_jj, p_ii])
                else:
                    norm += get_sector_wgt(q, [p_ii, p_jj])



        elif sector_type == 11:
            # soft sector function sigma_ij_s
            sector_weight = get_sector_wgt_S(q, p_sector)
            # now normalise it
            norm = 0.
            for (ii, jj) in self.all_sector_list:
                print('BBB1 - ii : ' + str(ii) + '; ' + 'jj : ' + str(jj))
                # the sum runs only on the sectors with the first leg
                # equal to the one at hand
                if ii != self.leg_numbers[0] and jj != self.leg_numbers[0]:
                # if ii != self.leg_numbers[0]:
                    # print('Continuing case')
                    continue
                print('BBB1 passed - ii : ' + str(ii) + '; ' + 'jj : ' + str(jj))
                # ii runs over final state particles only
                if ii <=2:
                    raise MadEvent7Error('WARNING, sector index ii cannot be %s' % ii)
                p_ii = PS_point[ii]
                p_jj = PS_point[jj]
                #logger.info('AAA - S p_ii : ' + str(ii) + '; ' + str(p_ii))
                # logger.info('AAA - S p_jj : ' + str(jj) + '; ' + str(p_jj))
                norm += get_sector_wgt_S(q, [p_ii, p_jj])
                # print('Norm : ' + str(norm))


        elif sector_type == 12:
            # soft sector function sigma_ji_s
            sector_weight = get_sector_wgt_S(q, [p_sector[1],p_sector[0]])
            # now normalise it
            norm = 0.
            for (ii, jj) in self.all_sector_list:
                # print('BBB2 - ii : ' + str(ii) + '; ' + 'jj : ' + str(jj))
                # the sum runs only on the sectors with the first leg
                # equal to the one at hand
                if ii != self.leg_numbers[1] and jj != self.leg_numbers[1]:
                # if jj != self.leg_numbers[1]:
                    continue
                # ii runs over final state particles only
                if ii <=2:
                    raise MadEvent7Error('WARNING, sector index ii cannot be %s' % ii)
                p_ii = PS_point[ii]
                p_jj = PS_point[jj]
                #logger.info('AAA - S p_ii : ' + str(ii) + '; ' + str(p_ii))
                #logger.info('AAA - S p_jj : ' + str(jj) + '; ' + str(p_jj))
                norm += get_sector_wgt_S(q, [p_jj, p_ii])


        elif sector_type == 2:
            # collinear sector function sigma_ij_c
            sector_weight = get_sector_wgt_C(q, p_sector)
            # add sigma_ji_c for j final
            if self.leg_numbers[1] > 2:
                sector_weight += get_sector_wgt_C(q, [p_sector[1],p_sector[0]])
            # now normalise it
            norm = 0.
            for (ii, jj) in self.all_sector_list:
                # the sum runs only on the sectors with the two legs
                # equal to the ones at hand
                if not (ii in self.leg_numbers and jj in self.leg_numbers):
                    continue
                # ii runs over final state particles only
                if ii <=2:
                    raise MadEvent7Error('WARNING, sector index ii cannot be %s' % ii)
                p_ii = PS_point[ii]
                p_jj = PS_point[jj]
                # logger.info('AAA - C p_ii : ' + str(ii) + '; ' + str(p_ii))
                # logger.info('AAA - C p_jj : ' + str(jj) + '; ' + str(p_jj))
                if jj <= 2:
                    norm = sector_weight
                else:
                    norm += get_sector_wgt_C(q, [p_ii, p_jj]) + get_sector_wgt_C(q, [p_jj, p_ii])


        elif sector_type == 3:
            # soft-collinear sector function
            sector_weight = get_sector_wgt_CS(q, p_sector)
            # it is already with the correct normalisation
            norm = 1.

        return sector_weight / norm


    def __str__(self):
        """ String representation of this sector. """

        return "(%s)"%(','.join('%d'%ln for ln in self.leg_numbers))


class SectorGenerator(generic_sectors.GenericSectorGenerator):
    """ Class responsible for generating the correct list of sectors to consider for specific processes."""

    def __init__(self, *args, **opts):
        super(SectorGenerator, self).__init__(*args, **opts)

    @staticmethod
    def me_metadata_calls(process_names):
        """Initialize the resolved and linked underlying processes before any cuts."""
        names = sorted(set(name.rstrip('_') for name in process_names
                           if name and name != 'dummy'))
        return '\n'.join('      CALL %s_INITIALISE_ME_METADATA()' % name for name in names)

    @staticmethod
    def read_limits_template(directory):
        """Append shared kernels only when a wrapper needs them."""
        with open(pjoin(directory, 'IR_tmp.f')) as stream:
            source = stream.read()
        for name in ('HC_SC_gluon', 'CC_gluon_parents'):
            if ('m2_'+name.lower()+'(' in source.lower() and
                    'function m2_'+name.lower()+'(' not in source.lower()):
                with open(pjoin(directory, name+'.f')) as stream:
                    source += '\n' + stream.read()
        return source

    def __call__(self, contrib_definition, defining_process, counterterms=None,
                 integrated_counterterms=None, export_options=None):
        """ Given a particular contribution definition, a particular defining process instance and the counterterms contained, this
        function must build the list of sectors to consider (or None if the subtraction
        does not require any) as well as the list of counterterms to consider for each of them.
        The list returned has the following format:

            all_sectors = [ sector_1, sector_2, ... ]

        where each sector_<i> is a dictionary with the following format:

            sector_<i> = {
                'sector'    :   sector_instance_or_identifier (exact format is up to the subtraction_scheme but must be callable)
                'counterterms' : [list of counterterm indices (as per the ordering in self.counterterms of the integrand) to be considered],
                'integrated_counterterms' : [list of tuples (counterterm indices, input_mapping_index) for integrated CT to be considered],
                'recoiler' : [recoiler leg]
            }

        """


        # return None if there are zero unresolved particles (virtual)

        if contrib_definition.n_unresolved_particles == 0:
            return None

        # Point to the proper sector generation routine: NLO R / NNLO RR / NNLO RV
        str_contrib = contrib_definition.get_shell_name().split('_')
        if str_contrib[0] == 'NLO':
            pass
        elif str_contrib[0] == 'NNLO' and str_contrib[1] == 'RR':
            import madgraph.iolibs.template_files.subtraction.subtraction_schemes.torino.sectors_for_RR as sectors_for_RR
            all_sectors = sectors_for_RR.SectorGeneratorRR(export_options=export_options).write_RR_templates(
                                contrib_definition, defining_process, counterterms, integrated_counterterms)
            return
        elif str_contrib[0] == 'NNLO' and str_contrib[1] == 'RV':
            import madgraph.iolibs.template_files.subtraction.subtraction_schemes.torino.sectors_for_RV as sectors_for_RV
            all_sectors = sectors_for_RV.SectorGeneratorRV(export_options=export_options).write_RV_templates(
                                contrib_definition, defining_process, counterterms, integrated_counterterms)
            return

        model = defining_process.get('model')
        initial_state_PDGs, final_state_PDGs = defining_process.get_cached_initial_final_pdgs()
        all_PDGs = initial_state_PDGs, final_state_PDGs

        leglist = defining_process.get('legs')
        #gl
        #print('Print from sectors.py')
        #print(defining_process.shell_string())
        #print(contrib_definition.get_shell_name())
        #print(contrib_definition.process_definition.get('id'))

        all_sectors = []
        all_sector_legs = []
        all_sector_id_legs = []
        all_sector_recoilers = []

        pert_dict = fks_common.find_pert_particles_interactions(model)
        colorlist = [model['particle_dict'][l['id']]['color'] for l in leglist]

        #print('leglist : ' + str(leglist))
        #print('colorlist : ' + str(colorlist))

## Ez
#        logger.info("sectors.py: SectorGenerator,__call__")
#        for i,col_i in zip(leglist,colorlist):
#            logger.info("leg: "+str(i)+"\n"+str(col_i))

        # the following is adapted from the very old FKS_from_real implementation
        # in the FKS formalism, i_fks is the parton associated with the soft singularities
        # however, the sector_weight function is agnostic on which parton
        # generates soft singularities
        fks_j_from_i = {}
        for i, col_i in zip(leglist, colorlist):
            if col_i == 1:
                continue
            if not i.get('state'):
                continue
            fks_j_from_i[i.get('number')] = [] # not strictly needed

            for j, col_j in zip(leglist, colorlist):
                if col_j == 1:
                    continue
                if j.get('number') == i.get('number') :
                    continue

                #if i is not a gluon, then j must not be a final state gluon
                if i['id'] != 21 and j['id'] == 21 and j['state']:
                    continue

#                #if both i and j are gluons, then keep just the case in which i (number) < j (number)
#                if i['id'] == 21 and j['id'] == 21 and j['state']:
#                    if j.get('number') < i.get('number') :
#                        continue
#
                #if j and i are quarks and antiquark in the final state, let j be the quark
                #  this is needed in order to comply with the fct combine_ij inside fks_common
                if i['id'] == -j['id'] and j['state']:
                    if j['id'] < 0:
                        continue

                ijlist = fks_common.combine_ij(fks_common.to_fks_leg(i, model),
                                               fks_common.to_fks_leg(j, model),
                                               model, pert_dict)
                if not ijlist:
                    ijlist = fks_common.combine_ij(fks_common.to_fks_leg(j, model),
                                                   fks_common.to_fks_leg(i, model),
                                                   model, pert_dict)

                # print('list of ij : ' + str(ijlist))

                for ij in ijlist:
                    # copy the defining process, remove i and j
                    # and replace them by ij.
                    new_process = copy.copy(defining_process)
                    # this is a temporary hack waiting that squared_orders for
                    #  defining_process are correctly passed
                    ##if set(new_process['squared_orders'].values()) == set([0,]):
                    # MZ this may not be optimal, but keep for the moment
                    new_process['squared_orders'] = {}

                    new_leglist = copy.copy(leglist)
                    new_leglist[min([leglist.index(i), leglist.index(j)])] = ij
                    new_leglist.pop(max([leglist.index(i), leglist.index(j)]))
                    new_process['legs'] = new_leglist
                    #print('new_leglist NLO : ' + str(new_leglist))
                    if diagram_generation.Amplitude(new_process).get('diagrams'):
                        fks_j_from_i[i.get('number')].append(j.get('number'))
                        a_sector = {
                            'sector': None,
                            'counterterms': None,
                            'integrated_counterterms': None,
                            'recoiler' : None
                        }
                        a_sector['sector'] = Sector(leg_numbers=(i.get('number'), j.get('number')))
                        a_sector['recoiler'] = recoiler_function.get_recoiler(defining_process,(i.get('number'),j.get('number')))
                        all_sector_recoilers.append(a_sector['recoiler'].get('number'))
                        #print('Leg number : ' + str(a_sector['sector']))
                        #gl
                        all_sector_legs.append(i.get('number'))
                        all_sector_legs.append(j.get('number'))
                        # keep track of the masses
                        a_sector['sector'].masses = (model.get('particle_dict')[i.get('id')]['mass'],
                                                     model.get('particle_dict')[j.get('id')]['mass'])
                        #print('Masses : ' + str(a_sector['sector'].masses))
# gl
                        # keep track of the particles' identity
                        a_sector['sector'].id = (i.get('id'), j.get('id'))
                        all_sector_id_legs.append(i.get('id'))
                        all_sector_id_legs.append(j.get('id'))
                        #print('Identities : ' + str(a_sector['sector'].id))

                        all_sectors.append(a_sector)
                        logger.info('NLO sector found, legs %d, %d' % a_sector['sector'].leg_numbers)

        if not all_sectors:
            logger.critical('WARNING, no sectors found for %s' % defining_process.nice_string())

        # up to here we have identified all the sectors.
        #  Now for each sector we need to find the corresponding counterterms
        #  We also need to add the variable all_sector_list to each of
        #  them, containing the list of all sectors (needed to normalise
        #  the weight function
        all_sector_list = [s['sector'].leg_numbers for s in all_sectors]
        all_sector_mass_list = [s['sector'].masses for s in all_sectors]

        # gl
        all_sector_id_list = [s['sector'].id for s in all_sectors]

        print(all_sector_id_list)

        #gl
        all_local_counterterms_list = []
        necessary_ct_list = [] # [S_gi, S_gj, C_ij, SC_ij]
        # counterterm objects, one list per sector, with the same slots as
        # necessary_ct_list: necessary_ct[isector][slot]
        necessary_ct = []
        for s in all_sectors:
            #print('s in sectors : ' + str(s))
            s['sector'].all_sector_list = all_sector_list
            s['sector'].all_sector_mass_list = all_sector_mass_list
            # gl
            s['sector'].all_sector_id_list = all_sector_id_list
            #print('s all_sector_list : ' + str(all_sector_list))
            print('s all_sector_id_list : ' + str(all_sector_id_list))

            if counterterms is not None:
                s['counterterms'] = []
                necessary_ct_list_one = [0]*4
                necessary_ct_one = [0]*4
                for i_ct, ct in enumerate(counterterms):
                    #print('i_ct + ct : ' + str(i_ct) + ' and ' + str(ct))
                    #print('ct : ' + str(ct))
                    #print('masses : ' + str(all_sector_mass_list))
                    current = ct.nodes[0].current
                    singular_structure = current.get('singular_structure').substructures[0]
                    all_legs = singular_structure.get_all_legs()
                    if singular_structure.name()=='S':
                        if all_legs[0].n == s['sector'].leg_numbers[0]: # should match to "i"
                            s['counterterms'].append(i_ct)
                            necessary_ct_list_one[0] =  'S_g' # 1
                            necessary_ct_one[0] = ct
# # # gl
                        # j can be soft only if it is a final-state gluon
                        if s['sector'].id[0] == 21 and s['sector'].id[1] == 21 \
                                and s['sector'].leg_numbers[1] > 2:
                            s['counterterms'].append(i_ct)
                            necessary_ct_list_one[1] = 'S_g' # 1
                            necessary_ct_one[1] = ct

                    if singular_structure.name()=='C':
                        # Collinear counterterms only for sectors made of massless
                        # partons: collinear limits involving massive particles are
                        # not singular. Check the masses of *this* sector (the old
                        # check looked at all_sector_mass_list[1] and used 'break',
                        # which also dropped later counterterms of the sector).
                        if any(str(mass).upper() != 'ZERO' for mass in s['sector'].masses):
                            continue

                        if not singular_structure.substructures:
                            # pure-collinear CT: include if the legs match those of the sector
                            if sorted([l.n for l in all_legs]) == sorted(s['sector'].leg_numbers):
                                s['counterterms'].append(i_ct)
                                if s['sector'].leg_numbers[1] <= 2:
                                    # initial-state splitting, j initial and i final:
                                    # HC_I<j>F<i>, with <j>,<i> = q (quark or
                                    # antiquark) or g (2209.09123, eq. (eq:CijRdef))
                                    qg = lambda pdg: 'g' if pdg == 21 else 'q'
                                    necessary_ct_list_one[2] = 'HC_I%sF%s' % (
                                        qg(s['sector'].id[1]), qg(s['sector'].id[0]))
                                elif s['sector'].id[0] == 21 and s['sector'].id[1] == 21:
                                    necessary_ct_list_one[2] = 'HC_gg' # 1
                                    #necessary_ct_list_one[3] = 'SC_gg' # 1
                                elif s['sector'].id[0] == 21 and s['sector'].id[1] != 21:
                                    necessary_ct_list_one[2] = 'HC_gq' # 1
                                    #necessary_ct_list_one[3] = 'SC_gq' # 1
                                elif s['sector'].id[1] == 21 and s['sector'].id[0] != 21:
                                    necessary_ct_list_one[2] = 'HC_gq' # 1
                                else :
                                    necessary_ct_list_one[2] = 'HC_qqx' # 1
                                necessary_ct_one[2] = ct
#                         else:
#                             #soft-collinear CT: include only if, on top of the previous condition,
#                             #  the soft leg matches the first sector leg
#                             if sorted([l.n for l in all_legs]) == sorted(s['sector'].leg_numbers) and \
#                                singular_structure.substructures[0].legs[0].n == s['sector'].leg_numbers[0]:
#                                 s['counterterms'].append(i_ct)
#                                 necessary_ct_list[3] = 'SC_gq'
#                                 necessary_ct_one[3] = ct
# # # gl
#                             if s['sector'].id[0] == 21 and s['sector'].id[1] == 21:
#                                 if sorted([l.n for l in all_legs]) == sorted(s['sector'].leg_numbers) and \
#                                     singular_structure.substructures[0].legs[0].n == s['sector'].leg_numbers[1]:
#                                     s['counterterms'].append(i_ct)
#                                     necessary_ct_list[3] = 'SC_gg'
#                                     necessary_ct_one[3] = ct


                all_local_counterterms_list.append(s['counterterms'])
                necessary_ct_list.append(necessary_ct_list_one)
                necessary_ct.append(necessary_ct_one)

            # Irrelevant if this NLO example, but let me specify all of them explicitly so as to make the strucuture clear.
            if integrated_counterterms is not None:
                s['integrated_counterterms'] = {}
                for i_ct, ct in enumerate(integrated_counterterms):
                    # For now enable all integrated counterterms. Notice that the value None in this dictionary
                    # is interpreted as all input mappings contributing, but for the sake of example here
                    # we list explicitly each index.
                    s['integrated_counterterms'][i_ct] = range(len(ct['input_mappings']))

        print('necessary cts : ' + str(necessary_ct_list))

######################################### Write fortran template files for n+1 body #############################################

        # Set writer
        writer = writers.FortranWriter

        # TODO: point to the right process directory
        dirmadnklo=os.getcwd()
        dirpath = pjoin(dirmadnklo, glob_one("%s/NLO_R_x_R_*" % get_user_dir(),
                                             'real-emission (NLO_R_x_R_*) directory'))
        dirpath = pjoin(dirpath, 'SubProcesses', \
                       "P%s" % defining_process.shell_string())
#        if len(glob.glob(dirpath)) == 0:
#            dirpath = ''
#            dirpath = pjoin(dirmadnklo,glob.glob("%s/NNLO_RR_x_RR_*" % interface.user_dir_name[0])[0])
#            dirpath = pjoin(dirpath, 'SubProcesses', \
#                       "P%s" % defining_process.shell_string())
            #return
#            if glob.glob(dirpath):
                #import madgraph.iolibs.template_files.subtraction.subtraction_schemes.torino.sectors_for_RR as sectors_for_RR
                #all_sectors = sectors_for_RR.SectorGeneratorRR().write_RR_templates(
                #    contrib_definition, defining_process, counterterms, integrated_counterterms,
                #            all_sectors, all_sector_legs, all_sector_id_legs, all_sector_recoilers,
                #            all_sector_list, all_sector_mass_list, all_sector_id_list,
                #            all_local_counterterms_list, necessary_ct_list, necessary_ct,
                #            dirmadnklo, dirpath)
                                                    #model, initial_state_PDGs, final_state_PDGs, all_PDGs, leglist,
                                                    #all_sectors, all_sector_legs, all_sector_id_legs, all_sector_recoilers,
                                                    #all_sector_list, all_sector_mass_list, all_sector_id_list,
                                                    #all_local_counterterms_list, necessary_ct_list, necessary_ct,
                                                    #dirmadnklo, dirpath, defining_process
                                                    #)
#                return
#            else:
#                return
                #dirpath = ''
                #dirpath = pjoin(dirmadnklo,glob.glob("%s/NNLO_RV_x_R_*" % interface.user_dir_name[0])[0])
                #dirpath = pjoin(dirpath, 'SubProcesses', \
                #       "P%s" % defining_process.shell_string())
                #if glob.glob(dirpath):
                #    return



######### Import Born-level PDGs from proc/SupProcesses directory

        sys.path.append(pjoin(dirmadnklo,"%s/SubProcesses" % get_user_dir()))
        import Born_PDGs as PDGs_from_Born


#==================================================================================
#  Necessary template files for real subprocess directories
#
#       - all_sector_list.inc
#       - NLO_K_template.f
#       - NLO_Rsub_template.f
#       - driver_template.f
#       - testR_template.f
#       - NLO_IR_limits_template.f
#       - get_Born_PDGs.f
#       - makefile_npo_template.f
#       - virtual_recoiler.inc (needed for checking recoiler consistency)
#
#       - links from Born to Real subproc directories
#       - links from Born to Virtual subproc directories
#
#==================================================================================


######### Write all_sector_list.inc

        self.write_all_sector_list_include(writers.FortranWriter, dirpath, all_sector_list)
        len_sector_list = len(all_sector_list)
        K_sector_lists = defaultdict(lambda: defaultdict(list))


######### Write NLO_K_isec_jsec.f, NLO_Rsub_isec_jsec.f

        overall_sector_info = []
        # Set replace_dict for NLO_K_isec_jsec.f
        replace_dict_ct = {}
        # Set replace_dict for NLO_Rsub_isec_jsec.f
        replace_dict_int_real = {}

        replace_dict_limits = {}

        # ------------------------------------------------------------------------------
        # Initialize all counterterm placeholders to avoid KeyErrors in templates
        # This ensures even SC_gg / SC_gq (soft-collinear) terms have dummy entries.
        # They will be overwritten later when actual process names are found.
        # ------------------------------------------------------------------------------
        necessary_default_ct_list = ['S_g', 'HC_gg', 'HC_gq', 'HC_qqx',
                                     'HC_IqFg', 'HC_IgFg', 'HC_IgFq', 'HC_IqFq']
        for ct in necessary_default_ct_list:
            replace_dict_limits['proc_prefix_%s' % ct] = 'dummy'
        # ------------------------------------------------------------------------------

        # List of necessary underlying Born strings and particle PDGs
        Born_processes = []
        # List of dirpathLO of the necessary underlying Born
        path_Born_processes = []
        # Link LO files to each real process directory
        dirpathLO_head = pjoin(dirmadnklo, glob_one("%s/LO_*" % get_user_dir(),
                                                    'Born (LO_*) directory'))
        necessary_default_ct_list = ['S_g', 'HC_gg', 'HC_gq', 'HC_qqx']


        for i in range(0,len(all_sector_list)):
            list_M2 = []
            list_str_def_M2 = []
            list_int_real = []
            mapping = []
            mapping_str = ''
            isec = all_sector_list[i][0]
            jsec = all_sector_list[i][1]
            id_isec = all_sector_id_list[i][0]
            id_jsec = all_sector_id_list[i][1]
            # Extract the reference particle leg from recoiler_function.py
            iref = all_sector_recoilers[i]
            replace_dict_ct['iref'] = iref
            # Check isec != jsec
            if isec == jsec:
                raise MadEvent7Error('Wrong sector indices %d,%d!' % (isec,jsec))
            replace_dict_ct['isec'] = isec
            replace_dict_ct['jsec'] = jsec
            replace_dict_limits['isec'] = isec
            replace_dict_limits['jsec'] = jsec
            replace_dict_limits['proc_prefix_real'] = str(defining_process.shell_string(schannel=True,
                                        forbid=True, main=False, pdg_order=False, print_id = False))

            # Initialise ct routines to 'dummy'
            #for k in range(0, len(necessary_default_ct_list)):
            #    replace_dict_limits['proc_prefix_%s' % necessary_default_ct_list[k]] = 'dummy'

            # replace_dict_limits['proc_prefix_S_g'] = 'dummy'
            # replace_dict_limits['proc_prefix_C_gg'] = 'dummy'
            # replace_dict_limits['proc_prefix_C_gq'] = 'dummy'
            # replace_dict_limits['proc_prefix_C_qqx'] = 'dummy'
            # replace_dict_limits['proc_prefix_SC_gg'] = 'dummy'
            # replace_dict_limits['proc_prefix_SC_gq'] = 'dummy'

            # Update sector_info dictionary
            sector_info = {
                'isec'          :   0,
                'jsec'          :   0,
                'iref'          :   0,
                'mapping'       :   [],
                'Born_str'      :   '',
                'Born_PDGs'     :   [],
                'path_to_Born'  :   '',
                'alt_Born_str'  :   '',
                'alt_Born_path' :   ''
            }
            sector_info['isec'] = isec
            sector_info['jsec'] = jsec
            sector_info['iref'] = iref


            # Phase-space mapping (abc) of the sector, the one of its
            # hard-collinear counterterm (2209.09123, eq. (eq:CijRdef)):
            #   j final                 : (ijr), FFF or FFI (r initial)
            #   j initial, r initial    : (ijr), FII
            #   j initial, r final      : (irj), FFI
            if jsec <= 2 and iref > 2:
                mapping = [('isec', isec), ('iref', iref), ('jsec', jsec)]
            else:
                mapping = [('isec', isec), ('jsec', jsec), ('iref', iref)]
            sector_info['mapping'] = [mapping[0][1], mapping[1][1], mapping[2][1]]

            # Reference momentum iA for the azimuth of the radiation: the first
            # initial-state particle by default; with initial-state partons in
            # the mapping it would be collinear to the emitter or the recoiler,
            # so take the first final-state particle outside the mapping
            iA = 1
            if min(sector_info['mapping']) <= 2:
                iA = min(l.get('number') for l in leglist if l.get('state') and
                         l.get('number') not in sector_info['mapping'])

            #specify (abc) mapping choice
            mapping_str = """ \
                iU = %s
                iS = %s
                iB = %s
                iA = %d ! reference for the azimuth of the radiation
            """ % (mapping[0][0], mapping[1][0], mapping[2][0], iA)
            overall_sector_info.append(sector_info)

            # Initialise NLO_IR_limits.f for every sector [ij]
            string = "c Collection of relevant limits for sector [%d,%d]" %(isec,jsec)
            NLO_IR_limits_tmp_path = dirmadnklo + '/tmp_fortran/tmp_files/NLO_limits/'
            # NLO_IR_limits_<i>_<j>.f is assembled in memory: header line,
            # then the template of each needed counterterm
            IR_limits_str = string + '\n'

            for j in range(0, len(necessary_ct_list[i])):
                # if necessary_ct_list[i][j] != 0:
                #    list_str_def_M2.append('DOUBLE PRECISION M2_%s\n' % necessary_ct_list[i][j])
                #    list_M2.append('K%s=K%s+M2_%s(isec,jsec,iref,xs,xp,xsb,xpb,wgt,xj,nitR,1d0,wgt_chan,ierr)\n'
                #                       % (necessary_ct_list[i][j].split("_")[0], necessary_ct_list[i][j].split("_")[0], necessary_ct_list[i][j]))
                #    list_M2.append('if(ierr.eq.1)goto 999\n')
                if necessary_ct_list[i][j] ==  0:
                    continue
                elif j == 0:
                    if id_isec != 21:
                        raise MadEvent7Error('%d is not a gluon!' % isec)
                    list_str_def_M2.append('DOUBLE PRECISION M2_%s\n' % necessary_ct_list[i][j])
                    list_M2.append('K%s=K%s+M2_%s(isec,xs,xp,wgt,xj,xjB,nitR,1d0,wgt_chan,ierr)\n'
                                       % (necessary_ct_list[i][j].split("_")[0], necessary_ct_list[i][j].split("_")[0], necessary_ct_list[i][j]))
                    list_M2.append('if(ierr.eq.1)goto 999\n')
                    # Write ct template in NLO_IR_limits
                    with open(pjoin(NLO_IR_limits_tmp_path, necessary_ct_list[i][j] + '.f')) as ct_template:
                        IR_limits_str += ct_template.read()
                    K_sector_lists['S'][(isec,)].append((isec,jsec))
                elif j == 1:
                    continue
                elif j == 2:
                    if (isec == iref) or (jsec == iref):
                        raise MadEvent7Error('Wrong recoiler %d,%d,%d!' % (isec,jsec,iref))
                    list_str_def_M2.append('DOUBLE PRECISION M2_%s\n' % necessary_ct_list[i][j])
                    list_M2.append('K%s=K%s+M2_%s(isec,jsec,iref,xs,xp,xsb,xpb,wgt,xj,nitR,1d0,wgt_chan,ierr)\n'
                                   % (necessary_ct_list[i][j].split("_")[0], necessary_ct_list[i][j].split("_")[0], necessary_ct_list[i][j]))
                    list_M2.append('if(ierr.eq.1)goto 999\n')
                    # Write ct template in NLO_IR_limits
                    with open(pjoin(NLO_IR_limits_tmp_path, necessary_ct_list[i][j] + '.f')) as ct_template:
                        IR_limits_str += ct_template.read()
                    K_sector_lists['C'][(isec,jsec)].append((isec,iref))
                    # gg sector with j final: add sigma(jsec,iref) for the Wc,ij
                    # sector function (with j initial there is no sector (j,i),
                    # since only final-state partons can be soft, and Wc = 1)
                    if (necessary_ct_list[i][1] !=  0) and jsec > 2:
                        K_sector_lists['C'][(isec,jsec)].append((jsec,iref))



            # outside loop on necessary_ct_list
            str_def_M2 = " ".join(list_str_def_M2)
            replace_dict_ct['str_def_M2'] = str_def_M2
            str_M2 = " ".join(list_M2)
            str_int_real = " ".join(list_int_real)
            replace_dict_ct['str_M2'] = str_M2

            # Channel decomposition (run_card channel_decomposition, off by
            # default): the local counterterm split into pieces, one per
            # momentum mapping (iU,iS,iB) -- each soft dipole (isec,l,m) and
            # the hard-collinear piece (isec,jsec,iref) on the Born of its own
            # mapping. Used by local_counter_chan_NLO_<i>_<j> (NLO_K) and by
            # setup_channels_<i>_<j> (NLO_Rsub).
            chan_has_soft = necessary_ct_list[i][0] != 0
            chan_hc = necessary_ct_list[i][2] if necessary_ct_list[i][2] != 0 else None
            chan_soft_block = ''
            if chan_has_soft:
                chan_soft_block = """c     soft pieces: one per dipole (l,m) and mapping (isec,ke,kr):
c     (isec,l,m), and for the dipole between the two initial-state
c     partons (l = 2, m = 1) its two partial fractions, on (isec,2,1)
c     and (isec,1,2) (see M2_S_g)
      do m=1,nexternal-1
         if(.not.isNLOQCDparton(m))cycle
         if(m.eq.isec)cycle
         do l=m+1,nexternal
            if(.not.isNLOQCDparton(l))cycle
            if(l.eq.isec)cycle
            nmap=1
            if(l.le.2)nmap=2
            do imap=1,nmap
               ke=l
               kr=m
               if(imap.eq.2)then
                  ke=m
                  kr=l
               endif
               ldip=l
               mdip=m
               kedip=ke
               wsel=0d0
               if(chtrip(1,ichan).eq.isec.and.chtrip(2,ichan).eq.ke.and.chtrip(3,ichan).eq.kr)wsel=1d0
               wch=wsel*wfill
               val=M2_%s(isec,xs,xp,wgt,xj,xjB,nitR,1d0,wch,ierr)
               if(ierr.eq.1)goto 999
               KT(ipass)=KT(ipass)+val
               KC(ipass)=KC(ipass)+wsel*val
            enddo
         enddo
      enddo
      ldip=0
      mdip=0
      kedip=0
""" % necessary_ct_list[i][0]
            chan_hc_block = ''
            if chan_hc:
                abc = (mapping[0][0], mapping[1][0], mapping[2][0])
                chan_hc_block = """c     hard-collinear piece, on the Born of its own mapping (%s,%s,%s)
      call phase_space_CS_inv(%s,%s,%s,xp,xpbhc,nexternal,leg_PDGs,xjcs,mapped_labels)
      if(xjcs.eq.0d0)goto 999
      call invariants_from_p(xpbhc,nexternal-1,xsbhc,ierr)
      if(ierr.ne.0)goto 999
      wsel=0d0
      if(chtrip(1,ichan).eq.%s.and.chtrip(2,ichan).eq.%s.and.chtrip(3,ichan).eq.%s)wsel=1d0
      wch=wsel*wfill
      val=M2_%s(isec,jsec,iref,xs,xp,xsbhc,xpbhc,wgt,xj,nitR,1d0,wch,ierr)
      if(ierr.eq.1)goto 999
      KT(ipass)=KT(ipass)+val
      KC(ipass)=KC(ipass)+wsel*val
""" % (abc + abc + abc + (chan_hc,))
            replace_dict_ct['chan_soft_block'] = chan_soft_block
            replace_dict_ct['chan_hc_block'] = chan_hc_block
            replace_dict_int_real['chan_has_soft'] = '.true.' if chan_has_soft else '.false.'
            replace_dict_int_real['chan_has_hc'] = '.true.' if chan_hc else '.false.'
            replace_dict_int_real['str_int_real'] = str_int_real
            replace_dict_int_real['NLO_process'] =  str(defining_process.shell_string(schannel=True,
                                        forbid=True, main=False, pdg_order=False, print_id = False))
            replace_dict_int_real['mapping_str'] = mapping_str
            replace_dict_int_real['NLO_proc_str'] = str(defining_process.shell_string(schannel=True,
                                        forbid=True, main=False, pdg_order=False, print_id = False) + '_')

            #if necessary_ct_list[i*5] == 1 or necessary_ct_list[i*5+1] == 1:
            if necessary_ct_list[i][0] != 0 or necessary_ct_list[i][1] != 0:
                # list of proc str permutations 'epem_ddx' for template
                # (and the same with the two initial states exchanged, used
                # if the Born exists only in that order, see Born_candidates)
                uB_proc, uB_proc_str_1 = self.Born_candidates(necessary_ct[i][0].current)
                for j in range(0,len(uB_proc)):
                    dirpathLO = pjoin(dirpathLO_head, 'SubProcesses', "P%s" % uB_proc_str_1[j])

                    if os.path.exists(dirpathLO):
                        replace_dict_int_real['strUB'] = uB_proc[j]
                        replace_dict_limits['proc_prefix_S_g'] = uB_proc[j]
                        overall_sector_info[i]['Born_str'] = uB_proc[j]
                        overall_sector_info[i]['path_to_Born'] = dirpathLO
                        if uB_proc[j] not in Born_processes:
                            Born_processes.append(uB_proc[j])
                            path_Born_processes.append(dirpathLO)
                        break
                    # grouped subprocesses have no a specific LO directory
                    if j == len(uB_proc) - 1:
                        extra_uB_proc = uB_proc[0]
                        replace_dict_int_real['strUB'] = extra_uB_proc
                        replace_dict_limits['proc_prefix_S_g'] = extra_uB_proc
                        overall_sector_info[i]['Born_str'] = extra_uB_proc

            if necessary_ct_list[i][2] != 0 : #== 1:
                # final- and initial-state splittings
                if True:
                    tmp_proc = 'proc_prefix_%s' % necessary_ct_list[i][2]
                    # # g > g + g
                    # if id_isec == 21 and id_jsec == 21:
                    #     tmp_proc = 'proc_prefix_HC_gg'
                    # # q(qx) > g + q(qx)
                    # elif id_isec == 21 and id_jsec != 21: # if there is a gluon in sector, it is always in the first position
                    #     tmp_proc = 'proc_prefix_HC_gq'
                    # # g > q(qx) + qx(q)
                    # else:
                    #     tmp_proc = 'proc_prefix_HC_qqx'

                    uB_proc, uB_proc_str_1 = self.Born_candidates(necessary_ct[i][2].current)
                    flag = False
                    for j in range(0,len(uB_proc)):
                        dirpathLO = pjoin(dirpathLO_head, 'SubProcesses', "P%s" % uB_proc_str_1[j])
                        if os.path.exists(dirpathLO):
                            replace_dict_int_real['strUB'] = uB_proc[j]
                            replace_dict_limits[tmp_proc] = uB_proc[j]
                            overall_sector_info[i]['Born_str'] = uB_proc[j]
                            overall_sector_info[i]['path_to_Born'] = dirpathLO
                            if uB_proc[j] not in Born_processes:
                                Born_processes.append(uB_proc[j])
                                path_Born_processes.append(dirpathLO)
                            break
                        else:
                            list_proc = []
                            filepdg = pjoin(dirpathLO_head,'../SubProcesses/Born_PDGs.py')
                            f = open(filepdg,"r")
                            while(True):
                                line = f.readline()
                                if(line != ''):
                                    list_proc.append(line)
                                else:
                                    break
                            f.close()
                            for k in range(len(list_proc)):
                                if(uB_proc[j] in list_proc[k]):
                                    extra_uB_proc = uB_proc[j]
                                    replace_dict_int_real['strUB'] = extra_uB_proc
                                    replace_dict_limits[tmp_proc] = extra_uB_proc
                                    overall_sector_info[i]['Born_str'] = extra_uB_proc

                                    #gl
                                    tmp_extra_uB_proc = extra_uB_proc.split("_")
                                    fs_flavours = [x for x in tmp_extra_uB_proc[-1]]
                                    for m in range(len(fs_flavours)):
                                        if fs_flavours[m] == 's':
                                            fs_flavours[m] = 'd'
                                        elif fs_flavours[m] == 'c':
                                            fs_flavours[m] = 'u'
                                    fs_flavours = "".join(fs_flavours)
                                    tmp_extra_uB_proc[-1] = fs_flavours
                                    overall_sector_info[i]['alt_Born_str'] = "_".join(tmp_extra_uB_proc)
                                    overall_sector_info[i]['alt_Born_path'] = pjoin(dirpathLO_head, 'SubProcesses', "P%s"
                                                                                    % "_".join(['1',overall_sector_info[i]['alt_Born_str']]))
                                    # the flavour replacement above is the e+e- grouping (s as d,
                                    # c as u); in general, the Born directory is the one that
                                    # groups the Born process (it has its leg_PDGs_<Born>.inc)
                                    if not os.path.exists(overall_sector_info[i]['alt_Born_path']):
                                        overall_sector_info[i]['alt_Born_str'], overall_sector_info[i]['alt_Born_path'] = \
                                            self.find_grouped_Born(dirpathLO_head, extra_uB_proc)
                                    #print(overall_sector_info[i]['alt_Born_str'])
                                    #print(overall_sector_info[i]['alt_Born_path'])

                                    flag = True
                                    break
                            if(flag == True):
                                break

            if necessary_ct_list[i][3] != 0 : #== 1:
                # Loop over sectors with final state particles only
                if isec > 2 and jsec > 2:
                    tmp_proc = 'proc_prefix_%s' % necessary_ct_list[i][3]
                    uB_proc = necessary_ct[i][2].current.shell_string_user(
                                schannel=True, forbid=True, main=False, pdg_order=False, print_id = False)
                    uB_proc_str_1 = necessary_ct[i][2].current.shell_string_user()
                    flag = False
                    for j in range(0, len(uB_proc)):
                        dirpathLO = pjoin(dirpathLO_head, 'SubProcesses', "P%s" % uB_proc_str_1[j])
                        if os.path.exists(dirpathLO):
                            replace_dict_int_real['strUB'] = uB_proc[j]
                            replace_dict_limits[tmp_proc] = uB_proc[j]
                            overall_sector_info[i]['Born_str'] = uB_proc[j]
                            overall_sector_info[i]['path_to_Born'] = dirpathLO
                            if uB_proc[j] not in Born_processes:
                                Born_processes.append(uB_proc[j])
                                path_Born_processes.append(dirpathLO)
                            break
                        else:
                            list_proc = []
                            filepdg = pjoin(dirpathLO_head,'../SubProcesses/Born_PDGs.py')
                            f = open(filepdg,"r")
                            while(True):
                                line = f.readline()
                                if(line != ''):
                                    list_proc.append(line)
                                else:
                                    break
                            f.close()
                            for k in range(len(list_proc)):
                                if(uB_proc[j] in list_proc[k]):
                                    extra_uB_proc = uB_proc[j]
                                    replace_dict_int_real['strUB'] = extra_uB_proc
                                    replace_dict_limits[tmp_proc] = extra_uB_proc
                                    overall_sector_info[i]['Born_str'] = extra_uB_proc

                                    #gl
                                    tmp_extra_uB_proc = extra_uB_proc.split("_")
                                    fs_flavours = [x for x in tmp_extra_uB_proc[-1]]
                                    for m in range(len(fs_flavours)):
                                        if fs_flavours[m] == 's':
                                            fs_flavours[m] = 'd'
                                        elif fs_flavours[m] == 'c':
                                            fs_flavours[m] = 'u'
                                    fs_flavours = "".join(fs_flavours)
                                    tmp_extra_uB_proc[-1] = fs_flavours
                                    overall_sector_info[i]['alt_Born_str'] = "_".join(tmp_extra_uB_proc)
                                    overall_sector_info[i]['alt_Born_path'] = pjoin(dirpathLO_head, 'SubProcesses', "P%s"
                                                                                    % "_".join(['1',overall_sector_info[i]['alt_Born_str']]))
                                    # the flavour replacement above is the e+e- grouping (s as d,
                                    # c as u); in general, the Born directory is the one that
                                    # groups the Born process (it has its leg_PDGs_<Born>.inc)
                                    if not os.path.exists(overall_sector_info[i]['alt_Born_path']):
                                        overall_sector_info[i]['alt_Born_str'], overall_sector_info[i]['alt_Born_path'] = \
                                            self.find_grouped_Born(dirpathLO_head, extra_uB_proc)
                                    #print(overall_sector_info[i]['alt_Born_str'])
                                    #print(overall_sector_info[i]['alt_Born_path'])

                                    flag = True
                                    break
                            if(flag == True):
                                break
            ###

            overall_sector_info[i]['Born_PDGs'] = getattr(PDGs_from_Born, "leg_PDGs_%s" % overall_sector_info[i]['Born_str'])
            # The sources of the sector (NLO_IR_limits, NLO_Rsub, driver, NLO_K,
            # testR) go to the sub-folder sector_<isec>_<jsec> of the P* directory,
            # where the executable is linked and run (see write_makefile_npo_file)
            secpath = self.sector_dir(dirpath, isec, jsec)
            # write NLO_IR_limits
            filename = pjoin(secpath, 'NLO_IR_limits_%d_%d.f' % (isec, jsec))
            #file = open(pjoin(dirmadnklo,"tmp_fortran/tmp_files/NLO_IR_limits_tmp.f")).read()
            file = IR_limits_str % replace_dict_limits
            from madgraph.iolibs.pyamplicol import selected_provider
            writer(filename).writelines(file, context={
                'pyamplicol': selected_provider(options=export_options) == 'pyamplicol'})

            ###

            replace_dict_int_real['isec'] = isec
            replace_dict_int_real['jsec'] = jsec
            replace_dict_int_real['UBgraphs'] = overall_sector_info[i]['Born_str']
            born_recoilers = recoiler_function.get_virtual_recoiler(overall_sector_info[i]['Born_PDGs'])
            replace_dict_int_real['len_iref'] = len(born_recoilers)
            replace_dict_int_real['born_recoilers'] = ','.join(str(leg) for pair in born_recoilers for leg in pair)
            filename_int_real = pjoin(secpath, 'NLO_Rsub_%d_%d.f' % (isec, jsec))
            file_int_real = open(pjoin(dirmadnklo,"tmp_fortran/tmp_files/NLO_Rsub_template.f")).read()
            replace_dict_int_real['me_metadata_calls'] = self.me_metadata_calls([
                replace_dict_int_real['NLO_proc_str'], overall_sector_info[i]['Born_str']])
            file_int_real = file_int_real % replace_dict_int_real
            writer(filename_int_real).writelines(file_int_real)
            UBgraphs = overall_sector_info[i]['Born_str']
            self.write_driver_npo_template(writer, secpath, dirmadnklo, i , isec, jsec, UBgraphs)


            # write NLO_K
            filename = pjoin(secpath, 'NLO_K_%d_%d.f' % (isec, jsec))
            file = open(pjoin(dirmadnklo,"tmp_fortran/tmp_files/NLO_K_template.f")).read()
            file = file % replace_dict_ct
            writer(filename).writelines(file)

            # write driver_npo_template
            #self.write_driver_npo_template(writer, dirpath, dirmadnklo, i , isec, jsec)



            # write testR

            iref_mass = model.get('particle_dict')[
                [l.get('id') for l in leglist if l.get('number') == iref][0]]['mass']
            self.write_testR_template_file(writer, secpath, dirmadnklo, defining_process,
                                                    i, isec, jsec, necessary_ct_list, mapping_str,all_sector_mass_list[i],
                                                    iref_mass, sector_info['mapping'])

        # check on overall_sector_info length
        if len(overall_sector_info) != len(all_sector_list):
            raise MadEvent7Error('WARNING, the list of sector-dictionary entries is not compatible with the total number of sectors!')


######### Check on real and virtual recoiler flavour

        leg_PDGs = []
        leg_PDGs.append(all_PDGs[0][0])
        leg_PDGs.append(all_PDGs[0][1])
        for i in range(0,len(final_state_PDGs)):
            leg_PDGs.append(all_PDGs[1][i])

        # Function for checking recoilers (apply get_collinear_mapped_labels, compare flavours)
        for i in range(0,len(overall_sector_info)):
            info = overall_sector_info[i]
            mapped_flavours, mapped_labels, parent_leg = recoiler_function.get_collinear_mapped_labels(
                        info['mapping'][0], info['mapping'][1], info['mapping'][2],
                        info['isec'], info['jsec'], leg_PDGs, info['Born_PDGs']
                        )
            v_rec = recoiler_function.get_virtual_recoiler(getattr(PDGs_from_Born, "leg_PDGs_%s" % info['Born_str']))
            for j in range(0,len(v_rec)):
                Born_parent = v_rec[j][0]
                Born_recoiler = v_rec[j][1]
                if mapped_labels[parent_leg-1] == Born_parent and mapped_labels[info['iref']-1] == Born_recoiler:
                    if mapped_flavours[info['iref']-1] != info['Born_PDGs'][Born_recoiler-1]:
                        raise MadEvent7Error('Recoiler flavours from (n+1) mapping (irec = (%d,%d)) '
                                             'and n virtual contribution (irec = (%d,%d)) do not match!'
                                             % (info['iref'], mapped_flavours[info['iref']-1],
                                                Born_recoiler, info['Born_PDGs'][Born_recoiler-1]))


######### Write get_Born_PDGs.f

        self.write_get_UnderLying_PDGs_file(writer, dirpath, overall_sector_info)
        #self.write_get_UnderLying_PDGs_file(writer, dirpath, overall_sector_info)

######### Write makefile_npo_template

        self.write_makefile_npo_file(writers.FileWriter, dirpath, dirmadnklo, defining_process, overall_sector_info)

######### Write all_K_sector_list

        max_sector_label = max(max(sector) for sector in all_sector_list)
        self.write_all_K_sector_list(writer,dirpath,len_sector_list,
                                     max_sector_label,K_sector_lists)

######### Write ajob_isec_jsec

        self.write_ajob_npo_file(writers.FileWriter, dirpath, dirmadnklo, overall_sector_info)

######### Link Born files to each real process directory

        self.link_files_from_B_to_R_dir(dirpath, Born_processes, path_Born_processes, overall_sector_info)

######### Link Born files to each virtual process directory
        #self.link_files_from_B_to_V_dir(dirpath, Born_processes, path_Born_processes, Born_PDGs)


# Links to virtual dir

        for i in range(0,len(Born_processes)):
            dirpath_virtual = pjoin(dirmadnklo, glob_one("%s/NLO_V*" % get_user_dir(),
                                                         'virtual (NLO_V*) directory'))
            dirpath_virtual = glob_one("%s/SubProcesses/*%s" % (dirpath_virtual, str(Born_processes[i])),
                                       'virtual subprocess directory for %s' % str(Born_processes[i]))
            
            if not glob.glob("%s/matrix.f" % dirpath_virtual):
                # symlink to Born ME
                os.symlink( "%s/matrix.f" % path_Born_processes[i], "%s/matrix.f" % dirpath_virtual )
                if len(glob.glob(dirpath_virtual + '/spin_correlations.inc')) == 0 :
                    os.symlink( path_Born_processes[i] + '/spin_correlations.inc', dirpath_virtual + '/spin_correlations.inc' )

                # writing virtual_recoilers.inc
                v_rec = recoiler_function.get_virtual_recoiler(getattr(PDGs_from_Born, "leg_PDGs_%s" % Born_processes[i]))
                data_v_rec = str(v_rec).replace('[','').replace(']','').replace(' ','').replace('(','').replace(')','')
                file = """ \
                  integer, parameter :: len_iref = %d
                  integer iref(2,len_iref)
                  data iref/%s/
                """ % (len(v_rec), data_v_rec)
                filename = pjoin(dirpath_virtual, 'virtual_recoilers.inc')
                writer(filename).writelines(file)

        return all_sectors



    #===========================================================================
    # write all_sector_list include file
    #===========================================================================

    def Born_candidates(self, Born_process):
        """Shell strings of the underlying Born process of a counterterm,
        for the template ('ddx_epem') and for the directory ('1_ddx_epem'),
        one per permutation of the final state. They are followed by the
        same strings with the two initial-state partons exchanged: after
        an initial-state splitting the Born may exist only in that order
        (e.g. d~ d > e+ e- for g d > e+ e- d, generated as d d~ > e+ e-
        with its mirror). Then the labels of the two initial states are
        exchanged by the flavour matching of get_mapped_labels (imap.f),
        and the Born momenta are built in that order."""
        opts = dict(schannel=True, forbid=True, main=False, pdg_order=False, print_id=False)
        uB_proc = list(Born_process.shell_string_user(**opts))
        uB_proc_str_1 = list(Born_process.shell_string_user())
        legs = Born_process.get('legs')
        if len(legs) > 1 and not legs[0].get('state') and not legs[1].get('state') \
                and legs[0].get('id') != legs[1].get('id'):
            swapped = copy.copy(Born_process)
            swapped_legs = copy.copy(legs)
            swapped_legs[0], swapped_legs[1] = legs[1], legs[0]
            swapped['legs'] = swapped_legs
            uB_proc += swapped.shell_string_user(**opts)
            uB_proc_str_1 += swapped.shell_string_user()
        return uB_proc, uB_proc_str_1


    def find_grouped_Born(self, dirpathLO_head, Born_str):
        """Born directory P<n>_<main> of the LO contribution that groups the
        Born process Born_str (it contains leg_PDGs_<Born_str>.inc), and its
        main process <main>, whose matrix_<main>.f has the accessor of
        Born_str too"""
        found = glob.glob(pjoin(dirpathLO_head, 'SubProcesses', 'P*', 'leg_PDGs_%s.inc' % Born_str))
        if len(found) != 1:
            raise MadEvent7Error('No (or more than one) Born directory with process %s: %s' % (Born_str, found))
        path = os.path.dirname(found[0])
        main = os.path.basename(path).split('_', 1)[1]
        return main, path


    def sector_dir(self, dirpath, isec, jsec):
        """Sub-folder sector_<isec>_<jsec> of the P* directory dirpath (created
        if needed): sources, executable and outputs of the sector."""
        secpath = pjoin(dirpath, 'sector_%d_%d' % (isec, jsec))
        if not os.path.isdir(secpath):
            os.makedirs(secpath)
        return secpath

    def write_all_sector_list_include(self, writer, dirpath, all_sector_list):

        # This file is included both in fixed-form (.f) and free-form (.f90) sources
        # (e.g. sectors2_module.f90). A single DATA statement gets a fixed-form '$'
        # continuation line once it exceeds 72 columns, which free form rejects; one
        # short DATA statement per sector avoids continuation lines altogether.
        file = """ \
          integer, parameter :: lensectors = %d
          integer all_sector_list(2,lensectors)""" % len(all_sector_list)
        for n, (ii, jj) in enumerate(all_sector_list, 1):
            file += """
          data all_sector_list(1,%d),all_sector_list(2,%d)/%d,%d/""" % (n, n, ii, jj)

        filename = pjoin(dirpath, 'all_sector_list.inc')
        writer(filename).writelines(file)

        return True


    #===========================================================================
    # write K_sector_list file
    #===========================================================================

    def write_all_K_sector_list(self,writer,dirpath,len_sector_list,
                                max_sector_label,K_sector_lists):

        file = """ \
          integer, parameter :: len  = %d
          integer l
          """ % (len_sector_list)

        minl = 1  # also initial-state partons (sectors (i,j) with j initial)
        for type, entries in K_sector_lists.items():

            maxl = max(max(key) for key in entries.keys())
            ndims = len(next(iter(entries.keys())))
            if ndims == 1:
                file += """ \
          integer %s_SECTOR_LIST(%d:%d,LEN,2)
          """ % (type,minl,maxl)
            elif ndims == 2:
                file += """ \
          integer %s_SECTOR_LIST(%d:%d,%d:%d,LEN,2)
          """ % (type,minl,maxl,minl,maxl)

        if 'S' not in K_sector_lists:
            file += """ \
            integer s_sector_list(1:1,1:1,2)
            """
        if 'C' not in K_sector_lists:
            file += """ \
          logical, parameter :: has_c_sectors = .false.
          integer c_sector_list(%d:%d,%d:%d,LEN,2)
            """ % (minl,max_sector_label,minl,max_sector_label)
        else:
            file += """ \
          logical, parameter :: has_c_sectors = .true.
            """

        file += """ \
        """

        for type, entries in K_sector_lists.items():

            ndims = len(next(iter(entries.keys())))
            file += """
!         data %s \n""" % (type)

            for key, lists in sorted(entries.items()):

                lists = list(set(lists))
                n_zeros = len_sector_list - len(lists)
                lists_extended = lists + [(0,0)]*n_zeros

                for n, (a,b) in enumerate(lists_extended, 1):
                    if n > len(lists):
                        if ndims == 1:
                            i = key[0]
                            file += """ \
          DATA (%s_SECTOR_LIST(%d,%d:%d,L),L=1,2) /%d*0/ \n""" % (type,i,n,len_sector_list,2*n_zeros)
                            break
                        elif ndims == 2:
                            i,j = key
                            file += """ \
          DATA (%s_SECTOR_LIST(%d,%d,%d:%d,L),L=1,2) /%d*0/ \n""" % (type,i,j,n,len_sector_list,2*n_zeros)
                            break
                    else:
                        if ndims == 1:
                            i = key[0]
                            file += """ \
          DATA (%s_SECTOR_LIST(%d,%d,L),L=1,2) /%d,%d/ \n""" % (type,i,n,a,b)
                        elif ndims == 2:
                            i,j = key
                            file += """ \
          DATA (%s_SECTOR_LIST(%d,%d,%d,L),L=1,2) /%d,%d/ \n""" % (type,i,j,n,a,b)

        if 'S' not in K_sector_lists:
            file += """
!         data S (dummy)
            DATA (S_SECTOR_LIST(1,1,L),L=1,2) /0,0/ \n"""

        if 'C' not in K_sector_lists:
            file += """
!         data C (dummy)
          DATA C_SECTOR_LIST /%d*0/ \n""" % ((max_sector_label-minl+1)**2*len_sector_list*2)

        filename = pjoin(dirpath, 'all_K_sector_list.inc')
        writer(filename).writelines(file)

        return True


    #===========================================================================
    # write driver_isec_jsec for real subprocess directory
    #===========================================================================

    def write_driver_npo_template(self, writer, dirpath, dirmadnklo, i , isec, jsec, UBgraphs):

        replace_dict = {}
        replace_dict['isec'] = isec
        replace_dict['jsec'] = jsec
        replace_dict['UBgraphs'] = UBgraphs

        # write driver
        filename = pjoin(dirpath, 'driver_%d_%d.f' % (isec, jsec))
        file = open(pjoin(dirmadnklo,"tmp_fortran/tmp_files/driver_npo_template.f")).read()
        file = file % replace_dict
        writer(filename).writelines(file)

        return True


    #===========================================================================
    # write file for testing limits, 'testR.f'
    #===========================================================================

    def write_testR_template_file(self, writer, dirpath, dirmadnklo, defining_process,
                                        i, isec, jsec, necessary_ct_list, mapping_str,mass_list,
                                        iref_mass='ZERO', mapping=None):

        replace_dict = {}
        replace_dict['isec'] = isec
        replace_dict['jsec'] = jsec

        limit_str = ''
        # FII mapping (j and r initial): x(1) = v, x(2) = (1-x)/(1-xbar),
        # and i is soft for x -> 1 alone (2209.09123, App. B)
        is_FII = is_FII_mapping(mapping)
        if necessary_ct_list[i][0] != 0 : #Si limit
            limit_str += """
c
c     soft limit"""

            if mass_list[-1] != 'ZERO' or is_FII:
                limit_str += """
      e=[0d0,1d0]
      l=[0d0,0d0]
      call do_limit_R_%d_%d('Si      ',e,l)
"""%(isec,jsec)
            else:
                limit_str += """
      e=[1d0,1d0]
      l=[0d0,0d0]
      call do_limit_R_%d_%d('Si      ',e,l)
"""%(isec,jsec)
        if necessary_ct_list[i][1] != 0 : #Sj limit
            #TODO for future: massive recoiler to be implemented
            limit_str += """
c
c     soft limit
      e=[1d0,1d0]
      l=[1d0,0d0]
      call do_limit_R_%d_%d('Sj      ',e,l)
"""%(isec,jsec)
        # Loop over sectors with final state particles only
        if isec > 2 and jsec > 2:
            if necessary_ct_list[i][2] != 0 : #Cij
                limit_str += """
c
c     collinear limit
        e=[0d0,1d0]
        l=[0d0,0d0]
      call do_limit_R_%d_%d('Cij     ',e,l)
"""%(isec,jsec)
            # spurious collinear limits with the recoiler exist only if the
            # partons involved are massless (otherwise they are not limits)
            if str(iref_mass).upper() == 'ZERO':
                limit_str += """
c
c     spurious collinear limit
        e=[1d0,0d0]
        l=[0d0,0d0]
      call do_limit_R_%d_%d('Cir     ',e,l)
"""%(isec,jsec)
                if str(mass_list[-1]).upper() == 'ZERO':
                    limit_str += """
c
c     spurious collinear limit
        e=[1d0,0d0]
        l=[1d0,0d0]
      call do_limit_R_%d_%d('Cjr     ',e,l)
"""%(isec,jsec)
        elif isec > 2 and jsec <= 2:
            # initial-state sectors (2209.09123, App. B)
            #   FII (ijr), r initial: x(1) = v, x(2) = (1-x)/(1-xbar)
            #     i // j: v -> 0;  i // r: v -> 1
            #   FFI (irj), r final:   x(1) = z, x(2) = (1-x)/(1-xbar)
            #     i // j: z -> 0;  i // r: x -> 1
            if is_FII:
                e_l_Cij, e_l_Cir = ('[1d0,0d0]', '[0d0,0d0]'), ('[1d0,0d0]', '[1d0,0d0]')
            else:
                e_l_Cij, e_l_Cir = ('[1d0,0d0]', '[0d0,0d0]'), ('[0d0,1d0]', '[0d0,0d0]')
            if necessary_ct_list[i][2] != 0 : #Cij
                limit_str += """
c
c     collinear limit
        e=%s
        l=%s
      call do_limit_R_%d_%d('Cij     ',e,l)
""" % (e_l_Cij + (isec,jsec))
            if str(iref_mass).upper() == 'ZERO':
                limit_str += """
c
c     spurious collinear limit
        e=%s
        l=%s
      call do_limit_R_%d_%d('Cir     ',e,l)
""" % (e_l_Cir + (isec,jsec))

        replace_dict['limit_str'] = limit_str
        replace_dict['NLO_proc_str'] = str(defining_process.shell_string(schannel=True,
                                        forbid=True, main=False, pdg_order=False, print_id = False) + '_')
        replace_dict['mapping_str'] = mapping_str

        # write testR
        filename = pjoin(dirpath, 'testR_%d_%d.f' %(isec,jsec) )
        file = open(pjoin(dirmadnklo,"tmp_fortran/tmp_files/testR_template.f")).read()
        file = file % replace_dict
        writer(filename).writelines(file)

        return True


    #===========================================================================
    # write 'get_Born_PDGs.f' to find labels/flavours of n-body kinematics
    #===========================================================================

    def write_get_UnderLying_PDGs_file(self,writer, dirpath, overall_sector_info):

        file = ''
        file += """ \
          subroutine get_UnderLying_PDGs(isec,jsec,ksec,lsec,npart,UnderLying_leg_PDGs)
          implicit none
          include 'nexternal.inc'
          integer isec, jsec, ksec, lsec
          integer npart
          integer Born_leg_PDGs(nexternal_UB)
          integer UnderLying_leg_PDGs(npart)
          \n"""

        for i in range(0,len(overall_sector_info)):

            replace_dict_tmp = {}
            replace_dict_tmp['isec'] = overall_sector_info[i]['isec']
            replace_dict_tmp['jsec'] = overall_sector_info[i]['jsec']
            replace_dict_tmp['tmp_PDGs'] = overall_sector_info[i]['Born_PDGs']

            if i == 0:
                replace_dict_tmp['if_elseif'] = 'if'
            else:
                replace_dict_tmp['if_elseif'] = 'elseif'

            file += """ \
               %(if_elseif)s(isec.eq.%(isec)d.and.jsec.eq.%(jsec)d) then
                  Born_leg_PDGs = %(tmp_PDGs)s \n""" % replace_dict_tmp

        file += """ \
          endif
          if(npart .eq. nexternal_UB) then
          UnderLying_leg_PDGs = Born_leg_PDGs
          else
          write(*,*) 'get_UnderLying_PDGs: error'
          write(*,*) 'npart must be equal to nexternal_UB'
          write(*,*) 'npart, nexternal_UB = ', npart, nexternal_UB
          write(*,*) 'exit...'
          stop
          endif
          return
          end
          """

        filename = pjoin(dirpath, 'get_UnderlyingProc_PDGs.f')
        writer(filename).writelines(file)

        return True

    #===========================================================================
    # write 'makefile' for real subprocesses
    #===========================================================================

    def write_makefile_npo_file(self, writer, dirpath, dirmadnklo, defining_process, overall_sector_info):

        replace_dict = {}
        proc_str = ''
        files_str = ''
        sector_str = ''
        sector_rule_str = ''
        phony_str = '.PHONY:'
        all_str = 'all: libs'
        proc_str += """PROC_FILES= get_UnderlyingProc_PDGs.o matrix_%s.o """ % defining_process.shell_string(
            schannel=True, forbid=True, main=False, pdg_order=False, print_id = False)

        seen_born = set()
        for item in overall_sector_info:
            born_str = item['Born_str']
            if item.get('path_to_Born') and born_str not in seen_born:
                proc_str += ' matrix_' + born_str + '.o'
                seen_born.add(born_str)
        # Borns grouped in the directory of another process (alt_Born_str,
        # whose matrix_<alt>.f also has the accessor of the grouped Born)
        for item in overall_sector_info:
            alt_str = item['alt_Born_str']
            if not item.get('path_to_Born') and alt_str and alt_str not in seen_born:
                proc_str += ' matrix_' + alt_str + '.o'
                seen_born.add(alt_str)

        replace_dict['proc_str'] = proc_str

        for i in range(0,len(overall_sector_info)):
            isec = overall_sector_info[i]['isec']
            jsec = overall_sector_info[i]['jsec']
            replace_dict['isec'] = isec
            replace_dict['jsec'] = jsec
            files_str += 'FILES_%d_%d= ' % (isec, jsec)
            files_str += '$(USR_FILES) driver_%d_%d.o ' % (isec, jsec)
            files_str += 'NLO_Rsub_%d_%d.o ' % (isec, jsec)
            files_str += 'NLO_IR_limits_%d_%d.o ' % (isec, jsec)
            if not glob.glob("%s/matrix_%s.f" % (dirpath, overall_sector_info[i]['Born_str'])):
                files_str += 'configs_%s.o ' % overall_sector_info[i]['Born_str']
                files_str += 'props_%s.o ' % overall_sector_info[i]['Born_str']
                files_str += 'decayBW_%s.o ' % overall_sector_info[i]['Born_str']
                files_str += 'leshouche_%s.o ' % overall_sector_info[i]['Born_str']

            files_str += 'testR_%d_%d.o ' % (isec, jsec)
            files_str += 'NLO_K_%d_%d.o $(PROC_FILES) $(COMMON_FILES)\n' % (isec, jsec)
            all_str += ' sector_%d_%d' % (isec, jsec)
            # The sources of the sector are in sector_<isec>_<jsec>/ (objects in
            # $(OBJ), as the shared ones), and so is the executable; the target
            # sector_<isec>_<jsec> (phony, as the folder has the same name) builds it.
            sec = 'sector_%d_%d' % (isec, jsec)
            phony_str += ' %s %s_libs' % (sec, sec)
            sector_rule_str += """
%%.o: %s/%%.f $(INCLUDE)
\t$(DEFAULT_F_COMPILER) -c $(FFLAGS) $(FDEBUG) -o $(OBJ)/$@ $<
""" % sec
            sector_str += """
%s_libs: libs %s

%s: %s/%s

%s/%s: $(FILES_%d_%d)
\t$(DEFAULT_F_COMPILER) $(patsubst %%,$(OBJ)/%%,$(FILES_%d_%d)) $(LIBS) $(llhapdf) $(LIBSC) -o $@
""" % (sec, sec, sec, sec, sec, sec, sec, isec, jsec, isec, jsec)
            self.write_sector_makefile(dirpath, isec, jsec)

        object_str = """
%.o: %.f $(INCLUDE)
\t$(DEFAULT_F_COMPILER) -c $(FFLAGS) $(FDEBUG) -o $(OBJ)/$@ $<

%.o: $(PATH_TO_USR_FILES)/%.f $(INCLUDE)
\t$(DEFAULT_F_COMPILER) -c $(FFLAGS) $(FDEBUG) -o $(OBJ)/$@ $<

%.o: $(PATH_TO_USR_FILES)/%.f90 $(INCLUDE)
\t$(DEFAULT_F_COMPILER) -c $(FFLAGS) $(FDEBUG) -o $(OBJ)/$@ $<

%.o: $(PATH_TO_USR_FILES)/%.cc
\t$(DEFAULT_CPP_COMPILER) -c $(CFLAGS) $(CDEBUG) $< -o $(OBJ)/$@ $(INC)
""" + sector_rule_str
        replace_dict['object_str'] = object_str
        replace_dict['sector_str'] = phony_str + '\n' + sector_str
        replace_dict['all_str'] = all_str
        replace_dict['files_str'] = files_str

        # write makefile
        filename = pjoin(dirpath, 'makefile' )
        file = open(pjoin(dirmadnklo,"tmp_fortran/tmp_files/makefile_npo_template")).read()
        file = file % replace_dict
        writer(filename).write(file)

        return True



 #===========================================================================
    # write 'makefile' for real subprocesses
    #===========================================================================

    def write_sector_makefile(self, dirpath, isec, jsec):
        """makefile in sector_<isec>_<jsec>/: 'make' there builds the sector with
        the makefile of the P* directory (where all objects are compiled)."""
        sec = 'sector_%d_%d' % (isec, jsec)
        with open(pjoin(self.sector_dir(dirpath, isec, jsec), 'makefile'), 'w') as f:
            f.write("""# The sources of this sector are compiled by the makefile of the
# P* directory (objects in ../obj-*); 'make' here (re)builds ./%s
all:
\t$(MAKE) -C .. %s

%s:
\t$(MAKE) -C .. %s

libs:
\t$(MAKE) -C .. libs

.PHONY: all libs %s
""" % (sec, sec, sec, sec, sec))
        return True

    def write_ajob_npo_file(self, writer, dirpath, dirmadnklo, overall_sector_info):

        replace_dict = {}
        proc_str = ''
        sec_str = ''
        # sector_str = ''
        # all_str = 'all: libs'
        # proc_str += """PROC_FILES= get_Born_PDGs.o matrix_%s.o """ % defining_process.shell_string(
        #     schannel=True, forbid=True, main=False, pdg_order=False, print_id = False)




        for i in range(0,len(overall_sector_info)):
            isec = overall_sector_info[i]['isec']
            jsec = overall_sector_info[i]['jsec']
            #replace_dict['isec'] = isec
            #replace_dict['jsec'] = jsec
            sec_str += 'isec=%d\n' %isec
            sec_str += 'jsec=%d\n' %jsec
            sec_str += '(cd sector_%d_%d && ./sector_%d_%d) 2>&1 &\n' %(isec,jsec,isec,jsec)
#             files_str += 'FILES_%d_%d= ' % (isec, jsec)
#             files_str += 'driver_%d_%d.o ' % (isec, jsec)
#             files_str += 'NLO_Rsub_%d_%d.o ' % (isec, jsec)
#             files_str += 'NLO_IR_limits_%d_%d.o ' % (isec, jsec)
#             if not glob.glob("%s/matrix_%s.f" % (dirpath, overall_sector_info[i]['Born_str'])):
#                 files_str += 'configs_%s.o ' % overall_sector_info[i]['Born_str']
#                 files_str += 'props_%s.o ' % overall_sector_info[i]['Born_str']
#                 files_str += 'decayBW_%s.o ' % overall_sector_info[i]['Born_str']
#                 files_str += 'leshouche_%s.o ' % overall_sector_info[i]['Born_str']

#             files_str += 'testR_%d_%d.o ' % (isec, jsec)
#             files_str += 'NLO_K_%d_%d.o $(PROC_FILES) $(COMMON_FILES) $(USR_FILES)\n' % (isec, jsec)
#             all_str += ' sector_%d_%d' % (isec, jsec)
#             sector_str += """
# sector_%d_%d_libs: libs sector_%d_%d

# sector_%d_%d: $(FILES_%d_%d)
# \t$(DEFAULT_F_COMPILER) $(patsubst %%,$(OBJ)/%%,$(FILES_%d_%d)) $(LIBS) $(LIBSC) -o $@
# """ %(isec, jsec,isec, jsec,isec, jsec,isec, jsec,isec,jsec)

#         object_str = """
# %.o: %.f $(INCLUDE)
# \t$(DEFAULT_F_COMPILER) -c $(FFLAGS) $(FDEBUG) -o $(OBJ)/$@ $<

# #%.o: $(PATH_TO_COMMON_FILES)/%.f $(INCLUDE)
# #\t$(DEFAULT_F_COMPILER) -c $(FFLAGS) $(FDEBUG) -o $(OBJ)/$@ $<

# %.o: $(PATH_TO_USR_FILES)/%.f $(INCLUDE)
# \t$(DEFAULT_F_COMPILER) -c $(FFLAGS) $(FDEBUG) -o $(OBJ)/$@ $<

# %.o: $(PATH_TO_USR_FILES)/%.cc
# \t$(DEFAULT_CPP_COMPILER) -c $(CFLAGS) $(CDEBUG) $< -o $(OBJ)/$@ $(INC)
# """
#         replace_dict['object_str'] = object_str
#         replace_dict['sector_str'] = sector_str
#         replace_dict['all_str'] = all_str
            replace_dict['sec_str'] = sec_str

        # write makefile
#        filename = pjoin(dirpath, 'ajob_%d_%d' %(isec,jsec) )
        filename = pjoin(dirpath, 'ajob1')
        file = open(pjoin(dirmadnklo,"tmp_fortran/tmp_files/ajob_template")).read()
        file = file % replace_dict
        writer(filename).write(file)
        os.chmod(filename, os.stat(filename).st_mode | stat.S_IEXEC)

        return True






    #===========================================================================
    # function for linking files to Real subprocess directory
    #===========================================================================

    def link_files_from_B_to_R_dir(self, dirpath, Born_processes, path_Born_processes, overall_sector_info):

        for i in range(0,len(overall_sector_info)):

            # Set up links to additional files related to the 'Born_str', independent of flavour-dependent Born string
            if not glob.glob(dirpath + '/ngraphs_%s.inc' % overall_sector_info[i]['Born_str']):
                os.symlink(dirpath + '/../../../Common_Files/ngraphs_%s.inc' % overall_sector_info[i]['Born_str'],
                           dirpath + '/ngraphs_%s.inc' % overall_sector_info[i]['Born_str'])
                os.symlink(dirpath + '/../../../Common_Files/configs_%s.f' % overall_sector_info[i]['Born_str'],
                           dirpath + '/configs_%s.f' % overall_sector_info[i]['Born_str'])
                os.symlink(dirpath + '/../../../Common_Files/props_%s.f' % overall_sector_info[i]['Born_str'],
                           dirpath + '/props_%s.f' % overall_sector_info[i]['Born_str'])
                os.symlink(dirpath + '/../../../Common_Files/decayBW_%s.f' % overall_sector_info[i]['Born_str'],
                           dirpath + '/decayBW_%s.f' % overall_sector_info[i]['Born_str'])
                os.symlink(dirpath + '/../../../Common_Files/leshouche_%s.f' % overall_sector_info[i]['Born_str'],
                           dirpath + '/leshouche_%s.f' % overall_sector_info[i]['Born_str'])

            # Set up link to matrix elements and their spin_correlation files related to the the flavour-dependent Born string
            dirmadnklo=os.getcwd()
            if not overall_sector_info[i]['path_to_Born']:
                #gl
                if not glob.glob("%s/matrix_%s.f" % (dirpath, overall_sector_info[i]['alt_Born_str'])):
                    os.symlink( "%s/matrix_%s.f" % (overall_sector_info[i]['alt_Born_path'], overall_sector_info[i]['alt_Born_str']),
                            "%s/matrix_%s.f" % (dirpath, overall_sector_info[i]['alt_Born_str']) )
                    os.symlink( overall_sector_info[i]['alt_Born_path'] + '/%s_spin_correlations.inc' % overall_sector_info[i]['alt_Born_str'],
                            dirpath + '/%s_spin_correlations.inc' % overall_sector_info[i]['alt_Born_str'] )
                continue

            if not glob.glob("%s/matrix_%s.f" % (dirpath, overall_sector_info[i]['Born_str'])):
                os.symlink( "%s/matrix_%s.f" % (overall_sector_info[i]['path_to_Born'], overall_sector_info[i]['Born_str']),
                            "%s/matrix_%s.f" % (dirpath, overall_sector_info[i]['Born_str']) )
                os.symlink( overall_sector_info[i]['path_to_Born'] + '/%s_spin_correlations.inc' % overall_sector_info[i]['Born_str'],
                            dirpath + '/%s_spin_correlations.inc' % overall_sector_info[i]['Born_str'] )
