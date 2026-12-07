#include "MC.hpp"

MC::MC(System &g, ParamDict &theParams, gsl_rng *&the_rg)
{

    if(theParams.is_key("ks0")) ks0 = std::stod(theParams.get_value("ks0"));
    if(theParams.is_key("kd0")) kd0 = std::stod(theParams.get_value("kd0"));
    if(theParams.is_key("kl0")) kl0 = std::stod(theParams.get_value("kl0"));
    if (kl0 < 0)
    {
        std::cout << "ERROR: kl0 must be >= 0, got " << kl0 << std::endl;
        exit(-1);
    }
    std::cout << "kl0 (apo/holo switch attempts per edge per sweep): " << kl0 << std::endl;
    if(theParams.is_key("do_vertex_only")) do_vertex_only = std::stod(theParams.get_value("do_vertex_only"));
    if(theParams.is_key("debug_sheet")) debug_sheet = std::stoi(theParams.get_value("debug_sheet"));
    if(theParams.is_key("debug_dimer_drug_removal")) debug_dimer_drug_removal = std::stoi(theParams.get_value("debug_dimer_drug_removal"));
    if(theParams.is_key("test_monomer_removal")) test_monomer_removal = std::stoi(theParams.get_value("test_monomer_removal"));
    if(theParams.is_key("allow_trimer_moves")) allow_trimer_moves = std::stoi(theParams.get_value("allow_trimer_moves"));
    if(theParams.is_key("allow_bridge_moves")) allow_bridge_moves = std::stoi(theParams.get_value("allow_bridge_moves"));
    if(theParams.is_key("allow_bridge_add_moves")) allow_bridge_add_moves = std::stoi(theParams.get_value("allow_bridge_add_moves"));
    if(theParams.is_key("allow_interior_moves")) allow_interior_moves = std::stoi(theParams.get_value("allow_interior_moves"));
    if(theParams.is_key("allow_addition_moves")) allow_addition_moves = std::stoi(theParams.get_value("allow_addition_moves"));
    if(theParams.is_key("allow_merge_moves")) allow_merge_moves = std::stoi(theParams.get_value("allow_merge_moves"));
    if (allow_merge_moves && allow_addition_moves == 1)
        std::cout << "WARNING: allow_merge_moves has no reverse addition move, so with allow_addition_moves = 1 the dynamics do not satisfy detailed balance" << std::endl;
    if(theParams.is_key("allow_release_moves")) allow_release_moves = std::stoi(theParams.get_value("allow_release_moves"));
    if(theParams.is_key("allow_split_moves")) allow_split_moves = std::stoi(theParams.get_value("allow_split_moves"));
    if(theParams.is_key("allow_chain_moves")) allow_chain_moves = std::stoi(theParams.get_value("allow_chain_moves"));
    if(theParams.is_key("log_removals")) log_removals = std::stoi(theParams.get_value("log_removals"));
    if (allow_chain_moves && allow_addition_moves == 1)
        std::cout << "WARNING: allow_chain_moves has no reverse addition move, so with allow_addition_moves = 1 the dynamics do not satisfy detailed balance" << std::endl;
    if (allow_release_moves && allow_addition_moves == 1)
        std::cout << "WARNING: allow_release_moves has no reverse addition move, so with allow_addition_moves = 1 the dynamics do not satisfy detailed balance" << std::endl;

    //***Set RNG***
    rg = the_rg;

}

MC::~MC() 
{
}

void MC::run_relax(System &g, int nsteps)
{
    for (int n=0; n<nsteps; n++){
        move_vertices(g);
        g.update_boundary();
    }
}

// void MC::run_production(System &g, int nsteps)
// {

//     for (int n=0; n<nsteps; n++){
//         sweep(g);
//         double ee = 0;
//         if (sweep_count % (g.get_obs().freq_log) == 0 ) 
//         {
            
//             if (g.Nhe==6) recenter(g);
//             g.update_boundary();
//             g.check_odd_neigh();
//             ee = g.compute_energy();

//             dump_lammps_traj_dimers(g, sweep_count);

//             time(&timer2);
//             seconds = difftime(timer2, timer1);

//             dump_analysis(g, ofile, sweep_count, seed, seconds);
//             dump_lammps_data_file(g, 22222222);
//             //dump_lammps_traj_restart(g, sweep);
//             dump_lammps_data_dimers(g, 11111111);

//             dump_restart_lammps_data_file(g, sweep_count);
//         }

//         if (sweep_count % freq_out == 0 )
//         {
//             time(&timer2);
//             seconds = difftime(timer2, timer1);
//             cout << "###################################################################" << endl;
//             cout << " ################ RUN TIME " << seconds << " SECONDS ###############" << endl;
//             cout << " ############# SWEEP " << sweep_count << "##############" << endl;
//             cout << "######### FRAME " << frame << " ##############" << endl;
//             cout << "######### ENERGY " << ee << " ##############" << endl;
//             cout << "######### ENERGY PER DIMER " << 2 * ee / g.Nhe << " ##############" << endl;
//             cout << "#########  NHE " << g.Nhe << " #######################" << endl;
//             cout << "#########  NHESURF " << g.boundary.size() << " ##############" << endl;
//             cout << "#########  NVSURF " << g.boundaryv.size() << " ##############" << endl;
//             cout << "#########  NV_BONDSURF " << g.boundaryvbond.size() << " ##############" << endl;
//             cout << "#########  NV5 " << g.Nv5 << " ##############" << endl;
//             cout << "#########  MONOMER ADDED " << monomeradded << " ##############" << endl;
//             cout << "#########  MONOMER REMOVED " << monomerremoved << " ##############" << endl;
//             cout << "#########  DIMER ADDED " << dimeradded << " ##############" << endl;
//             cout << "#########  DIMER REMOVED " << dimerremoved << " ##############" << endl;
//             cout << "#########  no rate REMOVED " << deletednorate << " ##############" << endl;
//             cout << "#########  Surface bound " << binding << " ##############" << endl;
//             cout << "#########  Surface Unbound " << unbinding << " ##############" << endl;
//             cout << "#########  DrugAdded " << drugadded << " ##############" << endl;
//             cout << "#########  DrugRemoved " << drugremoved << " ##############" << endl;
//             cout << "#########  ND " << g.Nd << " ##############" << endl;
//             cout << "#########  TYPE CHANGED " << typechanged << " ##############" << endl;
//             cout << "#########  WEDGE FUSION " << wedgefusion << " ##############" << endl;
//             cout << "#########  WEDGE FISSION " << wedgefission << " ##############" << endl;
//             cout << "#########  FUSION " << fusion << " ##############" << endl;
//             cout << "#########  FISSION " << fission << " ##############" << endl;
//             cout << "#########  FUSION HALFEDGES " << g.fusionhe.size() << " ##############" << endl;
//             cout << "#########  WEDGE FUSION HALFEDGES " << g.fusionwedgehe.size() << " ##############" << endl;
//             cout << "#########  ALL NEIGH " << g.all_neigh << " ##############" << endl;
//             cout << "#########  Nboundary " << g.Nboundary << " ##############" << endl;
//             cout << "#########  Bound Triangle " << boundtri << " ##############" << endl;
//             cout << "#########  Acceptance vmove " << (1.0 * g.accepted_vmove) / (1.0 * (g.accepted_vmove + g.rejected_vmove)) << "#################" << endl;
//             cout << "#########  Nvlast " << g.Nvlast << " Nhelast " << g.Nhelast << " ################" << endl;
//             cout << "#########  T4 " << g.NCD_T4_in << " T3 " << g.NCD_T3_in << " ################" << endl;
//         cout << "#########  NCD_Hex" << g.NCD_Hex << "#################"<<endl;
//             cout << "#########  avgAddInterval "<<avgAddInterval<<" ###############"<<endl;
//         }

//         int cc = check_bind_triangle(g);
//         if (cc > 0)
//         {
//             cout << "bound triangle" << endl;
//             g.update_boundary();
//             boundtri += cc;
//         }

//         g.check_odd_neigh();
        
//         if (g.Nhe>70 && g.Nhe < minHE_update_neigh && sweep_count % 10000 == 0)
//         {
//             double thispace=float(g.Nhe-lastNhe)/10000.0; //pace of adding Nhe per sweep_count
//             cout << "thispace "<< thispace <<endl; 
            
//             avgpace=(npace*avgpace+thispace)/(npace+1.0); //average pace of adding 

//             avgAddInterval=int(pow(10,(-1 * int(floor(log10(avgpace))) ) ) );
//             cout << "avgpace" << avgpace << " avgAddInterval " <<avgAddInterval << endl;
            
//             npace++;
//             lastNhe=g.Nhe;
//         }

//         if (g.Nhe > minHE_update_neigh && sweep_count % 10000 == 0)
//         {
//             g.update_neigh();
//             if (g.find_overlap_all() < 0)
//             {
//                 cout << "error overlap" << endl;
//                 dump_lammps_data_dimers(g, 5555555);
//                 exit(-1);
//             }
//         }
//         //see if capsid is growing or it is stalled in mixed morphology
//         if (g.Nhe > minHE_update_neigh && sweep_count % (10*avgAddInterval) == 0)
//         {    
//             update_geometry_parameters(g);
//             if ( g.Nhe - lastNhe<=2 ){
//                 if ((g.Nhe >= 220 && g.NCD_T4_in >=26 && g.NCD_T3_in >= 3  && g.Nsurf > 10 ) || 
//                     (g.Nhe >= 160 && g.NCD_T4_in >= 3 && g.NCD_T3_in >=16  && g.Nsurf > 10) || 
//                     (g.Nhe >= 200 && g.NCD_T4_in >= 5 && g.NCD_T3_in >=5  && g.Nsurf > 10) )
//                     {
//             //         cout << "STOP for now - mixed morph" << endl;
//                         g.update_boundary();
//                         dump_lammps_traj_dimers(g, int(sweep_count));
//                         dump_lammps_data_dimers(g, 44444444);
//                         dump_lammps_data_dimers(g, 11111111);
//                         time(&timer2);
//                         seconds = difftime(timer2, timer1);
//                         dump_analysis(g, ofile, sweep_count, seed, seconds);
//             //           exit(-1);
//                     }
//             }
            
            
//             if (sweep_count % (100*avgAddInterval) == 0)
//             {
                
//                 if (g.NCD_T4_in>0 && g.NCD_T3_in>0 && abs( g.Nhe - lastNheGrowth)<=4 ){
//                     fprintf(stderr, "STOP for now - not growing\n");
//                     g.update_boundary();
//                     //dump_lammps_traj_dimers(g, int(sweep_count));
//                     dump_lammps_data_dimers(g, 333333333);
//                     dump_lammps_data_dimers(g, 11111111);
//                     dump_restart_lammps_data_file(g, sweep_count);
//                     time(&timer2);
//                     seconds = difftime(timer2, timer1);
//                     dump_analysis(g, ofile, sweep_count, seed, seconds);
//                 //  exit(-1);
//                 }
//                 lastNheGrowth = g.Nhe;
//             }
//             lastNhe = g.Nhe;            
//         }

//         if (sweep_count == 200000000)
//         {

//             fprintf(stderr, "STOP for now - too long\n");
//             g.update_boundary();
//             dump_lammps_traj_dimers(g, int(sweep_count));
//             //dump_lammps_traj_restart(g, int(sweep_count));
//             dump_lammps_data_dimers(g, 77777777);
//             dump_restart_lammps_data_file(g, sweep_count);
//             time(&timer2);
//             seconds = difftime(timer2, timer1);
//             dump_analysis(g, ofile, sweep_count, seed, seconds);
//             exit(-1);
//         }

//         if (g.Nhe >= 310 || g.Nv >= 65)
//         {

//         // fprintf(stderr, "STOP for now - too large\n");
//             g.update_boundary();
//             dump_lammps_traj_dimers(g, int(sweep_count));
//             dump_lammps_data_dimers(g, 88888888);
//             dump_lammps_data_dimers(g, 11111111);
//             dump_restart_lammps_data_file(g, sweep_count);
//             time(&timer2);
//             seconds = difftime(timer2, timer1);
//             dump_analysis(g, ofile, sweep_count, seed, seconds);
//         // exit(-1);
//         }
//         sweep_count++;
//     }

//     //dump_lammps_traj_restart(g, int(sweep_count));
//     dump_lammps_traj_dimers(g, int(sweep_count));

//     //if (g.Nboundary == 1)
//     dump_restart_lammps_data_file(g, sweep_count);
//     //equilibrating final structure
//     for (int rstep = 0; rstep < (10 * freq_log); rstep++)
//     {
//         move_vertices(g, r);
//         g.update_boundary();
//         int ind1 = gsl_rng_uniform_int(r, g.Nhe);
//         int e1 = g.he[ind1].id;
//         int x = -1;

//         //change edge type
//         x = attempt_change_edge_type(g, e1, r);
//         if (x >= 0)
//             typechanged++;

//         if (sweep_count % freq_vis == 0)
//         {

//             dump_lammps_traj_dimers(g, int(sweep_count));
//         }
//         if (sweep_count % freq_out == 0)
//         {
//             time(&timer2);
//             seconds = difftime(timer2, timer1);
//             cout << "###################################################################" << endl;
//             cout << " ################  RUN TIME " << seconds << " SECONDS ###############" << endl;
//             cout << " ############# SWEEP " << sweep_count << "##############" << endl;

//             double ee = g.compute_energy();
//             cout << "######### ENERGY " << ee << " ##############" << endl;
//             cout << "######### ENERGY PER DIMER " << 2 * ee / g.Nhe << " ##############" << endl;
//         }
//         if (sweep_count % freq_log == 0)
//         {

//             time(&timer2);
//             seconds = difftime(timer2, timer1);

//             dump_analysis(g, ofile, sweep_count, seed, seconds);
//         }
//         sweep_count++;
//     }
// }

void MC::sweep(System &g)
{
    double ps_attempt = 0;
    int ss = 0;
    int ssadd = 0;

    /**************************************************/
    /*** Attempt MC moves at prescribed frequencies ***/
    /**************************************************/

    g.update_split_partners();

    /*** Vertex relaxation ***/
    move_vertices(g);

    if (do_vertex_only==1) return;

    /*** Nucleate/dissolve trimers of dimers (the minimal closed unit, or a
     * pendant one attached to the rest of the assembly by a single vertex)
     * ***/
    // Off by default: this is the only move that can destroy the base
    // triangular face entirely, and with typical mu values that is highly
    // favorable (see attempt_remove_trimer_dimer), so enabling it changes
    // the qualitative behavior of any simulation that currently relies on
    // the seed structure never fully disappearing. Existing configs that
    // don't set allow_trimer_moves are completely unaffected.
    if (allow_trimer_moves)
    {
        if (allow_addition_moves == 1 && gsl_rng_uniform(rg) < ks0)
        {
            int tt = attempt_add_trimer_dimer(g);
            if (tt > 0)
                trimeradded++;
        }
        if (gsl_rng_uniform(rg) < ks0)
        {
            int tt = attempt_remove_trimer_dimer(g);
            if (tt > 0)
                trimerremoved++;
        }
        // every move below this point assumes g.Nhe>=6
        if (g.Nhe == 0)
        {
            return;
        }
    }

    /*** Add/remove a "bridge" monomer: a single vertex bonded to 2 existing
     * vertices via 2 plain dimer edges, with no closing edge and no
     * adjacent triangular face on either side of either edge. This is a
     * distinct case from the trimer moves above -- attempt_remove_trimer_dimer
     * (and attempt_remove_monomer_dimer) both require at least one face to
     * anchor their placement/energy calculations on, which a heavily eroded
     * remnant can genuinely lack (see attempt_remove_monomer_bridge). Off by
     * default for the same reason as allow_trimer_moves. ***/
    if (allow_bridge_moves)
    {
        if (allow_addition_moves == 1 && allow_bridge_add_moves && gsl_rng_uniform(rg) < ks0)
        {
            int tt = attempt_add_monomer_bridge(g);
            if (tt > 0)
                bridgeadded++;
        }
        if (gsl_rng_uniform(rg) < ks0)
        {
            int tt = attempt_remove_monomer_bridge(g);
            if (tt > 0)
                bridgeremoved++;
        }
        if (g.Nhe == 0)
        {
            return;
        }
    }

    /*** Conformational change ***/
    if (g.Nhe==6){
        int ind = gsl_rng_uniform_int(rg, g.boundary.size());
            //cout <<"ind id" << ind<<endl;
        int hh = g.boundary[ind];
        int x = attempt_change_edge_type_tri(g, hh);
        if (x >= 0)
            typechanged++; 
    }
    else{
        for (int nc = 0; nc < g.Nhe/2; nc++)
        {
            int ind1 = gsl_rng_uniform_int(rg, g.Nhe);
            int e1 = g.he[ind1].id;
            int x = -1;
            x = attempt_change_edge_type(g, e1);
            if (x >= 0)
                typechanged++;
        }
    }

    /*** Apo/holo conformational switch: on average kl0 attempts per edge per sweep.
     * The fractional part of kl0*Nedges is attempted with the matching probability. ***/
    double nswitch = kl0 * (g.Nhe / 2);
    int nswitch_attempts = (int)nswitch;
    if (gsl_rng_uniform(rg) < nswitch - nswitch_attempts)
        nswitch_attempts++;
    for (int nc = 0; nc < nswitch_attempts; nc++)
    {
        int ind1 = gsl_rng_uniform_int(rg, g.Nhe);
        int e1 = g.he[ind1].id;
        int x = attempt_switch_apo_holo(g, e1);
        if (x >= 0)
            apoholochanged++;
    }

    /*** Remove/insert a dimer between two complete faces (works on a closed
     * shell). One direction per sweep, each with probability 1/2, so the pair
     * forms a single reversible move (see attempt_remove_interior_dimer). ***/
    if (allow_interior_moves && g.Nhe > 6)
    {
        g.update_boundary();
        if (gsl_rng_uniform(rg) < 0.5)
        {
            if (attempt_remove_interior_dimer(g) > 0)
                interiorremoved++;
        }
        else if (allow_addition_moves == 1)
        {
            if (attempt_add_interior_dimer(g) > 0)
                interioradded++;
        }
        g.update_boundary();
    }

    /*** Hole merge: remove a dimer separating a hole from another hole or
     * from a face (see attempt_remove_merge_dimer). Removal only. Like the
     * release below, it never leaves less than a single triangle
     * (only_triangle_left). ***/
    if (allow_merge_moves && g.Nhe > 6)
    {
        g.update_boundary();
        if (g.boundary.size() > 0 && gsl_rng_uniform(rg) < ks0 * g.Nsurf)
        {
            if (attempt_remove_merge_dimer(g) > 0)
                holemerged++;
            g.update_boundary();
        }
    }

    /*** Fragment release: a piece attached to the rest by a single vertex
     * leaves in one step (see attempt_release_fragment). Removal only. ***/
    if (allow_release_moves && g.Nhe > 6)
    {
        g.update_boundary();
        if (gsl_rng_uniform(rg) < ks0 * g.Nv)
        {
            if (attempt_release_fragment(g) > 0)
                fragmentreleased++;
            g.update_boundary();
        }
    }

    /*** Vertex split: separate dimers that meet at a vertex without a
     * contact, or across a single contact outside a complete triangle (see
     * attempt_split_vertex). ***/
    if (allow_split_moves && g.Nhe > 6)
    {
        g.update_boundary();
        if (gsl_rng_uniform(rg) < ks0 * g.Nv)
        {
            if (attempt_split_vertex(g) > 0)
                vertexsplit++;
            g.update_boundary();
        }
    }

    /*** Chain removal: dimers that are in no triangle, joined end to end
     * through vertices that hold only those two dimers, leave together (see
     * attempt_remove_chain). Removal only. Attempted with probability ks0 per
     * such dimer. ***/
    if (allow_chain_moves && g.Nhe > 0)
    {
        int nfree = 0;
        for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
            if (it->id < it->opid && !in_triangle(g, it->id) && !in_triangle(g, it->opid))
                nfree++;
        if (nfree > 0 && gsl_rng_uniform(rg) < ks0 * nfree)
        {
            g.update_boundary();
            if (attempt_remove_chain(g) > 0)
                chainremoved++;
            if (g.Nhe == 0)
                return; // the whole structure left (only with allow_trimer_moves)
            g.update_boundary();
        }
    }

    /*** Add monomers/dimers ***/
    ps_attempt = ks0 * g.Nsurf;
    if (allow_addition_moves == 1 && gsl_rng_uniform(rg) < ps_attempt)
    {
        //std::cout << "Attempt to add monomer/dimer" << std::endl;
        //std::cout << ps_attempt << std::endl;
        int ind = gsl_rng_uniform_int(rg, g.boundary.size());
        int e = g.boundary[ind];
        if (g.check_inside_overlap(e) > 0)
        {
            if(debug_sheet==1){
                std::cout << "Attempt to add monomer/dimer" << std::endl;
                //std::cout << ps_attempt << std::endl;
            }

            //TESTING
            //ssadd = -1;
            ssadd = attempt_add_monomer_dimer(g, e);
            //std::cout << ssadd << std::endl;
            if (ssadd > 1){
                dimeradded++;
                if(debug_sheet==1){
                    std::cout << "Dimer added" << std::endl;
                }
            }
            else if (ssadd > 0){
                monomeradded++;
                if(debug_sheet==1){
                    std::cout << "Monomer added" << std::endl;
                }
            }
            ssadd = -1;
            g.update_boundary();
        }
    }

    //Attempt to add drug-bound dimer
    if (allow_addition_moves == 1 && gsl_rng_uniform(rg) < ps_attempt)
    {
        int ind = gsl_rng_uniform_int(rg, g.boundary.size());
        int e = g.boundary[ind];
        if (g.check_inside_overlap(e) > 0)
        {
            ssadd = attempt_add_monomer_dimer_drug(g, e);
            if (ssadd > 1){
                dimeradded++;
                drugadded++;
            }
            ssadd = -1;
            g.update_boundary();
        }
    }


    if (g.Nhe>6) {

        /*** Remove monomers/dimers ***/
        ps_attempt = ks0 * g.Nsurf;
        if (gsl_rng_uniform(rg) < ps_attempt)
        {
            //std::cout << "Attempt to remove monomer/dimer" << std::endl;
            //std::cout << ps_attempt << std::endl;
            //if (sweep > 0 && g.Nhe > 6)
            if (g.Nhe > 6)
            {
                //std::cout << "Attempt to remove monomer/dimer 2" << std::endl;
                int ind = gsl_rng_uniform_int(rg, g.boundary.size());
                int e = g.boundary[ind];
                if (g.no_bond_boundary(e) > 0)
                {
                    ss = attempt_remove_monomer_dimer(g, e);
                    if (ss > 1)
                        dimerremoved++;
                    else if (ss > 0)
                        monomerremoved++;
                    ss = 0;
                    g.update_boundary();
                }
            }
        }

        //Attempt to remove drug-bound dimer
        if (gsl_rng_uniform(rg) < ps_attempt)
        {
            if (g.Nhe > 6)
            {
                int ind = gsl_rng_uniform_int(rg, g.boundary.size());
                int e = g.boundary[ind];
                if (g.no_bond_boundary(e) > 0)
                {
                    ss = attempt_remove_monomer_dimer_drug(g, e);
                    ss = 0;
                    if (ss > 1)
                    {
                        dimerremoved++;
                        drugremoved++;
                    }
                    //else if (ss > 0)
                        //  monomerremoved++;
                    ss = 0;
                    g.update_boundary();
                }
            }
        }

        if (g.Nhe > 15) 
        {
            int cc = -1;
            if (g.boundary.size() > 0)
            {
                // Attempt to close a 3-edge boundary hole into a bonded triangle.
                // Must be energy-gated (not the unconditional check_bind_triangle),
                // otherwise this move has acceptance 1 with no reverse move,
                // breaking detailed balance and preventing a closed shell from
                // ever disassembling regardless of gb0.
                int indbt = gsl_rng_uniform_int(rg, g.boundary.size());
                int hhbt = g.boundary[indbt];
                cc = attempt_bind_triangle(g, hhbt);
                // attempt_bind_triangle mutates (and calls update_boundary()
                // internally) regardless of whether it ends up accepting or
                // rejecting -- on rejection it manually restores the
                // boundary-chain fields (boundary_index/previd_boundary/
                // nextid_boundary) but never re-runs update_boundary(), so
                // derived per-vertex fields (heboundaryoutid,
                // heboundaryoutid2, doubleboundary) are left reflecting the
                // tentatively-closed topology instead of the restored one.
                // Those are exactly what attempt_fission/attempt_wedge_fission
                // key their own vertex selection and reject-path restoration
                // on, so a stale value here can silently corrupt the
                // boundary chain much later, in an unrelated move. Calling
                // update_boundary() unconditionally (matching every other
                // move in this function) keeps those fields honest either
                // way.
                g.update_boundary();
                if (cc > 0)
                {
                    cout << "bound triangle" << endl;
                    boundtri += cc;
                }
            }

            {
                // Reverse of attempt_bind_triangle: break a fully-bonded (interior)
                // triangle back open. Candidates are drawn from all half-edges
                // (not g.boundary) since this move must remain reachable even when
                // the shell is fully closed and g.boundary is empty.
                int indut = gsl_rng_uniform_int(rg, g.Nhe);
                int hhut = g.he[indut].id;
                int uu = attempt_unbind_triangle(g, hhut);
                g.update_boundary();
                if (uu > 0)
                {
                    cout << "unbound triangle" << endl;
                    unboundtri += uu;
                }
            }

            if (cc <= 0)
            {
                /*** Bind wedge ***/
                //if (gsl_rng_uniform(r) < pb_attempt){
                if(g.boundary.size()>0) {

                    int ind = gsl_rng_uniform_int(rg, g.boundary.size());
                    int hh = g.boundary[ind];
                    int tt = -1;
                    if (g.no_bond_boundary(hh) > 0)
                    {
                        tt = attempt_bind_wedge_dimer(g, hh);
                        if (tt > 0)
                            binding++;
                        tt = -1;
                    }
                    g.update_boundary();
                }

                /*** Unind wedge ***/
                if (g.boundaryvbond.size() > 0) // &&  gsl_rng_uniform(r) < pb_attempt)
                {
                    int ind = gsl_rng_uniform_int(rg, g.boundary.size());
                    int hh = g.boundary[ind];
                    if ((g.is_bond_in_boundary(hh) > 0) || (g.is_bond_out_boundary(hh) > 0))
                    {
                        //cout <<" trying unbind vv is " << vv <<endl;
                        int tt = attempt_unbind_wedge_dimer(g, hh);
                        if (tt > 0)
                            unbinding++;
                        tt = -1;
                        g.update_boundary();
                    }
                }

                if (g.Nsurf > 3){ // dont try if only last triangle is open

                    int movetype = gsl_rng_uniform_int(rg, 4);
                    switch (movetype)
                    {
            
                    case 0:
                        /*** Wedge fusion ***/
                        if (g.all_neigh > 0 )
                        {
                        //double kf0=1;
                        //double pf_attempt=kf0*g.Nsurf;
                        //if (gsl_rng_uniform(r) < pf_attempt)
                        //{
                        int ff = attempt_wedge_fusion(g);
                        g.update_boundary();
                        if (ff > 0)
                            wedgefusion++;
                        ff = 0;
                        //}
                        }
                        break;

                    case 1:
                        /*** Wedge fission ***/
                        {
                            //pf_attempt=kf0; //g.Nsurf
                            //if (gsl_rng_uniform(r) < pf_attempt)
                            //{
                            int ff = attempt_wedge_fission(g);
                            g.update_boundary();
                            if (ff > 0)
                                wedgefission++;
                            ff = 0;
                            //}
                        }
                        break;

                    case 2:
                        /*** Fusion ***/
                        if (g.all_neigh > 0 )
                        {
                            //double kf0=1;
                            //double pf_attempt=kf0;//g.Nsurf;
                            //if (gsl_rng_uniform(r) < pf_attempt)
                            //{
                            int ff = attempt_fusion(g);
                            g.update_boundary();
                            if (ff > 0)
                                fusion++;
                            ff = 0;
                        }
                        break;

                    case 3:
                        /*** Fission ***/
                        
                        {
                        //pf_attempt=kf0*.25; //g.Nsurf
                        //if (gsl_rng_uniform(r) < pf_attempt)
                        //{
                        //std::cout << "Attempting fission" << std::endl;
                        int ff = attempt_fission(g);
                        //std::cout << "done attempting fission. updating boundary..." << std::endl;
                        g.update_boundary();
                        /*for (vector<VTX>::iterator it2 = g.v.begin(); it2 != g.v.end(); ++it2){
                                std::cout << "it2->vid: " << it2->vid << std::endl;
                        }*/
                        for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
                        {
                            //std::cout << "it->vout: " << it->vout << std::endl;
                            int vout_in_v = 0;
                            for (vector<VTX>::iterator it2 = g.v.begin(); it2 != g.v.end(); ++it2){
                                //if(it->vout==776732) std::cout << "check: it->vout: " << it->vout << " it2->vid: " << it2->vid << std::endl;
                                if(it->vout==it2->vid) vout_in_v = 1;
                            }
                            if (vout_in_v==0){
                                std::cout << "WARNING: after update boundary: vout (" << it->vout << ") is not in the vextex id list!" << std::endl;
                            }
                        }
                        if (ff > 0)
                            fission++;
                        ff = 0;
                        //}
                        }
                        break;

                    }
                }


            }

        }
    }
    
    /*** Drug moves ***/
    
    double d_attempt = kd0 * g.Nhe;

    /*** Drug binding ***/
    //if (allow_addition_moves == 1 && gsl_rng_uniform(rg) < d_attempt)
    if (gsl_rng_uniform(rg) < d_attempt)
    {

        int ind = gsl_rng_uniform_int(rg, g.Nhe);
        //fprintf(stderr, "Attempt add drug, Nd=%d index=%d\n", g.Nd, ind );
        int e = g.he[ind].id;
        if ((g.he[ind].type == 0 || g.he[ind].type == 3))
        { //no_bond_boundary(e)>0) {
            //fprintf(stderr, "Attempt delete monomer\n" );
            ss = attempt_add_drug(g, e);
            if (ss > 0)
            { //cout << "drug added " << endl;
                drugadded++;
                //g.Nd++;
            }

            //g.update_index();

            ss = 0;
        }
    }
    g.update_boundary();
    

    /*** Drug unbinding ***/
    if (gsl_rng_uniform(rg) < d_attempt && g.Nd > 0)
    {

        int ind = gsl_rng_uniform_int(rg, g.Nhe);
        //fprintf(stderr, "Attempt delete drug, Nd=%d index=%d\n", g.Nd, ind );
        int e = g.he[ind].id;
        if (g.he[ind].type == 0 || g.he[ind].type == 3)
        { //no_bond_boundary(e)>0) {
            //fprintf(stderr, "Attempt delete monomer\n" );
            ss = attempt_remove_drug(g, e);
            if (ss > 0)
            { //cout << "drug removed " << endl;
                drugremoved++;
                //g.Nd--;
            }
            
            ss = 0;
        }
    }
    
    g.update_boundary();
                
}

void MC::move_vertices(System &g)
{
    /*** Attempt to move all vertices ***/
    //std::cout << "inin move_vertices"<<endl;
    if(no_del_vertex_counter>0) std::cout << "moving vertices after not deleting vertex" << std::endl;
    double *newv = new double[3];
    double *oldv = new double[3];

    int overlapflag = -1;
    double e1 = 0, e2 = 0, de = 0;
    //double e11=0;

    for (unsigned int i = 0; i < g.v.size(); i++)
    {
        //g.update_normals();
        //g.validate_surface();
        /* to test overlap */
        overlapflag = -1;
        // for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        //{
        //    g.update_half_edge(it->id);

        //}
        //g.update_normals();
        int ind = gsl_rng_uniform_int(rg, g.v.size());
        /* test !!!! */
        //int ind = i;
        //std::cout << " move " << ind <<endl;
        /* save initial energy */
        e1 = g.vertex_energy(g.v[ind].vid);
        /* test !!!!*/
        //e11=g.compute_energy();
        /* save old vertex coordinates */
        oldv[0] = g.v[ind].co[0];
        oldv[1] = g.v[ind].co[1];
        oldv[2] = g.v[ind].co[2];

        /* move the vertex to coordinates newv */
        g.move_v_epsilon(g.xi, oldv, newv, rg);
        if(no_del_vertex_counter>0) std::cout << "moved to new coords" << std::endl;

        /* update the coordinates of the vertex  */
        g.v[ind].co[0] = newv[0];
        g.v[ind].co[1] = newv[1];
        g.v[ind].co[2] = newv[2];

        /* update vertex geometry , normals , excluders */
        if(no_del_vertex_counter>0) std::cout << "about to update" << std::endl;
        g.update_geometry_vertex(ind);
        g.update_normals_vertex(ind);
        g.update_excluder_top_vertex(ind);
        if(no_del_vertex_counter>0) std::cout << "done" << std::endl;

        //for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        //{
        //    g.update_half_edge(it->id);

        //}
        //g.update_normals();
        /* save new energy */
        e2 = g.vertex_energy(g.v[ind].vid);

        /* check overlap */
        if(no_del_vertex_counter>0) std::cout << "checking overlap" << std::endl;
        if (g.Nhe > 20)
        {
            if (g.check_overlap_g(g.v[ind].vid) < 0)
            {
                overlapflag = 1;
            }
        }
        if(no_del_vertex_counter>0) std::cout << "done" << std::endl;

        de = e2 - e1;
        /* test !!!!*/
        //std::cout << "de                          "<< de  << " e2 "<< e2  << " e1 "<< e1 <<endl;
        //std::cout << "g.compute_energy()-e11      "<< g.compute_energy()-e11  << " g.compute_energy() "<< g.compute_energy() << " e11 "<< e11 <<endl;
        //std::cout << "de-(g.compute_energy()-e11) " << de-(g.compute_energy()-e11) << endl;

        /*if (abs(de-(g.compute_energy()-e11)>0.0000000001)) { 
                
                std::cout << "de                          "<< de  << " e2 "<< e2  << " e1 "<< e1 <<endl; 
                std::cout << "g.compute_energy()-e11      "<< g.compute_energy()-e11  << " g.compute_energy() "<< g.compute_energy() << " e11 "<< e11 <<endl;
                std::cout << "de-(g.compute_energy()-e11) " << de-(g.compute_energy()-e11) << endl; 

                std::cout << "vindex is " <<  ind <<endl;
                std::cout << "hein.size() " << g.v[ind].hein.size() <<endl;
                for (vector<int>::iterator ithe = g.v[ind].hein.begin(); ithe != g.v[ind].hein.end(); ithe++)
                {
                    int heindex0=g.heidtoindex[*ithe];
                    std::cout <<"heindex " <<heindex0<<endl;
                    std::cout << g.he[heindex0].n[0] <<" "<<g.he[heindex0].n[1] <<" "<<g.he[heindex0].n[2] <<" "<<endl;
                    std::cout << "next " << g.he[heindex0].nextid <<endl;
                    std::cout << "prev " << g.he[heindex0].previd <<endl;
                    if (g.is_surface(g.he[heindex0].opid)>0) 
                    {
                        int opindex0= g.heidtoindex[g.he[heindex0].opid];
                        std::cout <<"opindex " <<opindex0<<endl;
                        std::cout << g.he[opindex0].n[0] <<" "<<g.he[opindex0].n[1] <<" "<<g.he[opindex0].n[2] <<" "<<endl;
                        }
                }
                //g.validate_surface();
                std::exit(-1);
                
            }*/

        double crit = exp((-de) / g.T);

        /* reject the move if crit is not met or overlap */
        if (gsl_rng_uniform(rg) > crit || overlapflag == 1)
        {
            /* update vertex coordinates to oldv */
            g.v[ind].co[0] = oldv[0];
            g.v[ind].co[1] = oldv[1];
            g.v[ind].co[2] = oldv[2];

            /* update geometry normals excluders */
            g.update_geometry_vertex(ind);
            g.update_normals_vertex(ind);
            g.update_excluder_top_vertex(ind);
            //std::cout << " not accepted " << endl;
            g.rejected_vmove++;
        }
        else {
            g.accepted_vmove++;
            //############ move dist
            //ofstream myfile;
            //myfile.open ("movedist.txt", ios::out | ios::app);
            //myfile <<dis<<endl;
            //myfile.close();
            //############
        }
    
    }

    /* after all moves update surface neighbors */

    if(no_del_vertex_counter>0) std::cout << "updating surface neighbors" << std::endl;
    for (vector<int>::iterator it = g.boundaryv.begin(); it != g.boundaryv.end(); ++it)
    {
        g.update_neigh_vertex_and_neigh(*it);
    }
    if(no_del_vertex_counter>0) std::cout << "done" << std::endl;

    if(no_del_vertex_counter>0){ std::cout << "deleting newv, oldv" << std::endl;
    std::cout << "newv: " << newv[0] << " " << newv[1] << " " << newv[2] << std::endl;
    std::cout << "oldv: " << oldv[0] << " " << oldv[1] << " " << oldv[2] << std::endl;
}
    //delete[] newv;
    //delete[] oldv;
    if(no_del_vertex_counter>0) std::cout << "done" << std::endl;
}


int MC::move_one_vertex(System &g, int vid0)
{
    //std::cout << "inin move_vertices"<<endl;
    double *newv = new double[3];
    double *oldv = new double[3];

    int overlapflag = -1;
    double e1 = 0, e2 = 0, de = 0;
    
    overlapflag = -1;

    int ind = g.vidtoindex[vid0];
    /* test !!!! */
    //int ind = i;
    //std::cout << " move " << ind <<endl;
    /* save initial energy */
    e1 = g.vertex_energy(g.v[ind].vid);
    /* test !!!!*/
    //e11=g.compute_energy();
    /* save old vertex coordinates */
    oldv[0] = g.v[ind].co[0];
    oldv[1] = g.v[ind].co[1];
    oldv[2] = g.v[ind].co[2];

    /* move the vertex to coordinates newv */
    g.move_v_epsilon(g.xi, oldv, newv, rg);

    /* update the coordinates of the vertex  */
    g.v[ind].co[0] = newv[0];
    g.v[ind].co[1] = newv[1];
    g.v[ind].co[2] = newv[2];

    /* update vertex geometry , normals , excluders */
    g.update_geometry_vertex(ind);
    g.update_normals_vertex(ind);
    g.update_excluder_top_vertex(ind);

        
    e2 = g.vertex_energy(g.v[ind].vid);

    /* check overlap */
    if (g.Nhe > 20)
    {
        if (g.check_overlap_g(g.v[ind].vid) < 0)
        {
            overlapflag = 1;
        }
    }

    de = e2 - e1;
    

    double crit = exp((-de) / g.T);

        /* reject the move if crit is not met or overlap */
    if (gsl_rng_uniform(rg) <crit && overlapflag != 1)
    {
        //############ move dist
        //ofstream myfile;
        //myfile.open ("movedist.txt", ios::out | ios::app);
        //myfile <<dis<<endl;
        //myfile.close();
        //############
        g.update_neigh_vertex_and_neigh(vid0);
        return(1);
    }
    else{
        /* update vertex coordinates to oldv */
        g.v[ind].co[0] = oldv[0];
        g.v[ind].co[1] = oldv[1];
        g.v[ind].co[2] = oldv[2];

        /* update geometry normals excluders */
        g.update_geometry_vertex(ind);
        g.update_normals_vertex(ind);
        g.update_excluder_top_vertex(ind);
        //std::cout << " not accepted " << endl;
        
    }
    g.update_neigh_vertex_and_neigh(vid0);
    return(-1);
    
}


int MC::attempt_add_monomer_dimer(System &g, int heid0) //!!! Should update with pre_oipen wedge
{
    if(debug_sheet==1){
        std::cout << "in attempt_add_monomer-dimer" <<endl;
    }
    g.update_normals();

    if (g.is_boundary(heid0) < 0)
    {
        std::cout << " cannot add not on the !" << endl;
        std::exit(-1);
    }

    int etypenew1 = -1;
    int etypenew2 = -1;

    int heindex0 = g.heidtoindex[heid0];
    int etypeheid0 = g.he[heindex0].type;

    int bi = g.he[heindex0].boundary_index;
    //temp test
    if (bi == -1)
    {
        std::cout << "wrong boundary index in add monomer dimer" << endl;
        std::exit(-1);
    }

    //should not add if wedge fusion is possible
    g.update_fusion_pairs_he();

    if (g.he[heindex0].next_wedge_fusion_heid != -1 || g.he[heindex0].prev_wedge_fusion_heid != -1)
    {
        return -1;
    }
    //monomer with next

    //if (g.he[heindex0].nextid!=-1 && g.he[heindex0].previd!=-1) {std::cout <<" wrong not on boundary" <<endl; std::exit(-1); }
    int xid = -1;

    int vid0 = g.is_bond_out_boundary(heid0);
    int vin0 = g.is_bond_in_boundary(heid0);

    if (vid0 >= 0 && g.v[g.vidtoindex[g.he[heindex0].vin]].hein.size() < 6 && g.v[g.vidtoindex[g.he[g.heidtoindex[g.he[heindex0].nextid]].vin]].hein.size() < 6)
    {
        // no nead for this check bind triangle will take care of this
        /*if (g.he[g.heidtoindex[g.he[heindex0].nextid]].next_wedge_fusion_heid != -1 || g.he[g.heidtoindex[g.he[heindex0].nextid]].prev_wedge_fusion_heid != -1)
        {
            //std::cout << "g.he[heindex0].next_wedge_fusion_heid "<<g.he[heindex0].next_wedge_fusion_heid<<endl;
            //std::cout << "g.he[g.heidtoindex[g.he[heindex0].previd]].next_wedge_fusion_heid " << g.he[g.heidtoindex[g.he[heindex0].previd]].next_wedge_fusion_heid<<endl;
            //std::cout << "g.he[g.heidtoindex[g.he[heindex0].nextid]].next_wedge_fusion_heid" <<g.he[g.heidtoindex[g.he[heindex0].nextid]].next_wedge_fusion_heid <<endl;
            //std::exit(-1);
            return -1;
        }*/

        //std::cout << "00 add monomer with next"<<endl;
        /* ToDo unify add with next and add with prev */
        //int thisprev_heid=heid0;
        //int thisnext_heid=g.he[heindex0].nextid;
        xid = g.he[heindex0].nextid;
        int xidindex = g.heidtoindex[xid];

        if (g.is_bond_in_boundary(xid) != vid0 || g.is_bond_out_boundary(xid) != -1)
        {
            std::cout << "wrong bound on boundary" << endl;
            std::exit(-1);
        }
        else
        {
            //std::cout << "try add monomer" <<endl;
            int etypenew = -1;

            int etypexid = g.he[g.heidtoindex[xid]].type;
            // SELECTED TYPES

           /* if ((etypeheid0 == 2) && ((etypexid == 0) || (etypexid == 3)))
            {
                etypenew = 1;
            }
            else if (((etypeheid0 == 3) || (etypeheid0 == 0)) && (etypexid == 1))
            {
                etypenew = 2;
            }
            else if (((etypeheid0 == 3) && (etypexid == 3)))
            {
                etypenew = 3;
            }
            else if (((etypeheid0 == 0) && (etypexid == 0)) || ((etypeheid0 == 1) && (etypexid == 2)))
            {
                etypenew = 0;
            }
            else if ((etypeheid0 == 1) && (etypexid == 2))
            {
                if (gsl_rng_uniform(r) < 0.5)
                {
                    etypenew = 0;
                }
                else
                {
                    etypenew = 3;
                }
            }
            else
            {
                etypenew = gsl_rng_uniform_int(r, 4);
            }*/
	        etypenew=gsl_rng_uniform_int(rg, 4);
            double e1 = g.bend_energy(heindex0) + g.bend_energy(xidindex);
            // TYPES BASED ON Concentration
            /*if (gsl_rng_uniform(r) < g.cdProb) {
                    if (gsl_rng_uniform(r) < 0.5) {etypenew=0;}
                    else {etypenew=3; }
                } 
                else{
                    if (gsl_rng_uniform(r) < 0.5) {etypenew=1;}
                    else {etypenew=2; } 

                }  */
            // etypenew=gsl_rng_uniform_int(r,4);

            bool drug0 = 0;
            //bool drug1=0;
            /*if ((etypenew==3) ||(etypenew==0) ) {
                if (gsl_rng_uniform(r) < g.drugProb) {drug0=1; }
                if (gsl_rng_uniform(r) < g.drugProb) {drug1=1;  }
                }*/
            //std::cout << "g.he[heindex0].din" << g.he[heindex0].din<<endl;
            double gbb = g.find_dg(etypenew, etypeheid0, g.he[heindex0].din);
            gbb += g.find_dg(etypexid, etypenew, drug0);
            //std::cout << "add_monomer with prev" <<endl;

            //double e1=g.bend_energy(heindex0) + g.bend_energy(xidindex);
            int x = g.add_monomer(heid0, xid, etypenew);
            //int Nhelast2index = g.heidtoindex[g.Nhelast - 2];
            if (x > 0)
            {
                //double de=g.monomer_energy(g.Nhelast-1);
                int voutid = g.he[heindex0].vout;
                int vinid = g.he[xidindex].vin;
                vector<int> vecupdate;
                vecupdate.push_back(vinid);
                vecupdate.push_back(voutid);
                g.update_half_edge(heid0);
                g.update_half_edge(g.he[heindex0].opid);
                g.update_half_edge(xid);
                g.update_half_edge(g.he[xidindex].opid);
                g.update_half_edge(g.Nhelast - 1);
                //g.he[g.heidtoindex(g.Nhelast-1)].din=drug1;
                g.update_half_edge(g.Nhelast - 2);
                //g.he[g.heidtoindex[g.Nhelast-2]].din=drug0;
                g.he[g.heidtoindex[g.Nhelast - 1]].boundary_index = bi; // update boundary index
                g.update_boundary();

                //g.update_neigh_vertex(vinid);
                //g.update_neigh_vertex(voutid);
                g.update_geometry_vertex(g.vidtoindex[vinid]);
                g.update_normals_vertex(g.vidtoindex[vinid]);
                g.update_excluder_top_vertex(g.vidtoindex[vinid]);
                g.update_geometry_vertex(g.vidtoindex[voutid]);
                g.update_normals_vertex(g.vidtoindex[voutid]);
                g.update_excluder_top_vertex(g.vidtoindex[voutid]);

                // apo/holo state of the new edge (before its stretch energy is evaluated)
                double conf_factor = 1;
                double dg_conf = propose_new_edge_states(g, {g.Nhelast - 2}, conf_factor);
                double de = g.stretch_energy(g.heidtoindex[g.Nhelast - 2]);
                de += dg_conf;

                de += g.dimer_bend_energy(g.heidtoindex[g.Nhelast - 2]) + g.dimer_bend_energy(xidindex);
                de += g.bend_energy(heindex0) + g.bend_energy(xidindex)-e1; // g.dimer_bend_energy(heindex0);
                //de+=  ; //g.monomer_energy(heid0);
                //std::cout << " de is " << de <<endl;
                //double e2=g.compute_energy();
                //de += g.gb * 3 - g.mu;
                //gbb=gb0next+gb0prev;
                de += gbb - g.mu[etypenew];
                if(debug_sheet==1){
                    std::cout << "Binding free energy: " << gbb << ", chemical potential: " << g.mu[etypenew] << ", total: " << gbb - g.mu[etypenew] << std::endl;
                    if(de<0){
                        std::cout << "Favorable free energy! Found critical nucleus! Press any button to continue..." << std::endl;
                        std::cin.get();
                    }
                }
                /*int vinid=g.he[g.heidtoindex[g.Nhelast - 1]].vin;
                    int vindex0=g.vidtoindex[vinid];
                    g.update_neigh_vertex(vinid);
                    if (g.v[vindex0].vneigh.size() > 0)
                    {
                        for (vector<int>::iterator it =g. v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
                        {	
                            g.update_neigh_vertex(*it);
                        }
                    }
                    int voutid=g.he[g.heidtoindex[g.Nhelast - 1]].vout;
                    vindex0=g.vidtoindex[voutid];
                    if (g.v[vindex0].vneigh.size() > 0)
                    {
                        for (vector<int>::iterator it =g. v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
                        {	
                            g.update_neigh_vertex(*it);
                        }
                    }*/

                //double crit = 2.*g.z*g.K*g.K*g.K*exp((-de)/g.T);

                double crit = exp((-de) / g.T) / 2 * conf_factor;
                int overlapflag = -1;

                /* check overlap */
                for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                {
                    if (g.check_overlap_g(*it) < 0)
                        overlapflag = 1;
                }

                if (gsl_rng_uniform(rg) < crit && overlapflag == -1)
                {
                    //ToDo
                    // update next_prevoius surface

                    g.he[g.heidtoindex[g.Nhelast - 1]].boundary_index = bi;
                    g.v[g.vidtoindex[vid0]].doubleboundary = -1;
                    //no nead for this -- it should be closed by check bind triangle
                    /*if (g.he[g.heidtoindex[g.he[xidindex].nextid_boundary]].vout == g.he[g.heidtoindex[g.he[heindex0].previd_boundary]].vin)
                    {
                        g.set_prev_next(g.he[heindex0].previd_boundary, g.he[xidindex].nextid_boundary, g.Nhelast - 1);
                        g.set_prev_next(g.he[xidindex].nextid_boundary, g.Nhelast - 1, g.he[heindex0].previd_boundary);
                        g.set_prev_next(g.Nhelast - 1, g.he[heindex0].previd_boundary, g.he[xidindex].nextid_boundary);
                        g.Nboundary--;

                    }*/

                    //std::cout << "00 added monomer with next accepted"<<endl;
                    vecupdate.clear();
                    return 1;
                }
                /*deleting the added monomer */
                else
                {
                    /* ToDo update this with delete monomer */

                    int nextid0 = g.he[g.heidtoindex[g.Nhelast - 2]].nextid;
                    int previd0 = g.he[g.heidtoindex[g.Nhelast - 2]].previd;
                    int nextidboundary0 = g.he[g.heidtoindex[g.Nhelast - 1]].nextid_boundary;
                    int previdboundary0 = g.he[g.heidtoindex[g.Nhelast - 1]].previd_boundary;
                    //int xidindex=g.heidtoindex[xid];
                    if (nextid0 == -1 || previd0 == -1)
                    {
                        std::cout << "not accepted in add monomer!" << endl;
                        std::exit(-1);
                    }
                    if (g.delete_edge(g.Nhelast - 1) > 0)
                    {

                        g.he[heindex0].previd = -1;
                        g.he[xidindex].nextid = -1;

                        g.update_half_edge(heid0);
                        g.update_half_edge(g.he[heindex0].opid);
                        g.update_half_edge(xid);
                        g.update_half_edge(g.he[xidindex].opid);

                        // update boundary_index
                        g.he[heindex0].boundary_index = bi;
                        g.he[xidindex].boundary_index = bi;
                        g.set_prev_next_boundary(xid, nextidboundary0);
                        g.set_prev_next_boundary(previdboundary0, heid0);
                        g.set_prev_next_boundary(heid0, xid);
                        //std::cout << "updating index after deleting monomer (l 1077)" << std::endl;
                        g.update_index();
                        //std::cout << " MONOMER REMOVED AFTER addition xid1" <<endl;

                        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                        {
                            g.update_neigh_vertex(*it);
                        }

                        // no need to update nex previous surface
                        //std::cout << "00 added monomer with next removed"<<endl;
                        vecupdate.clear();
                        return -1;
                    }
                    else
                    {
                        std::cout << " could not delete_monomer HERE 4444";
                        std::exit(-1);
                    }
                }
            }
            else
            {

                //std::cout << "could not add monomer" <<endl;
                return -1;
            }
        }
    }

    //adding monomer  with previous
    else if (vin0 >= 0 && g.v[g.vidtoindex[g.he[heindex0].vout]].hein.size() < 6 && g.v[g.vidtoindex[g.he[g.heidtoindex[g.he[heindex0].previd]].vin]].hein.size() < 6)
    {
        //std::cout << "00 add monomer with previous"<<endl;
        xid = g.he[heindex0].previd;
        int xidindex = g.heidtoindex[xid];
        double e1 = g.bend_energy(heindex0) + g.bend_energy(xidindex);
        if (g.he[g.heidtoindex[g.he[heindex0].previd]].next_wedge_fusion_heid != -1 || g.he[g.heidtoindex[g.he[heindex0].previd]].prev_wedge_fusion_heid != -1)
        {
            return -1;
        }

        if (g.is_bond_out_boundary(xid) != vin0 || g.is_bond_in_boundary(xid) != -1)
        {
            std::cout << "wrong bound on boundary" << endl;
            std::exit(-1);
        }
        else
        {

            int etypexid = g.he[g.heidtoindex[xid]].type;
            int etypenew = -1;
            //std::cout  << "add_monomer with previous" <<endl;
            //BASED on types

            //get_monomer_etype(etypexid,etypeheid0,etypenew)
           /* if ((etypexid == 2) && ((etypeheid0 == 0) || (etypeheid0 == 3)))
            {
                etypenew = 1;
            }
            else if (((etypexid == 3) || (etypexid == 0)) && (etypeheid0 == 1))
            {
                etypenew = 2;
            }
            else if (((etypexid == 3) && (etypeheid0 == 3)))
            {
                etypenew = 3;
            }
            else if (((etypexid == 0) && (etypeheid0 == 0)) || ((etypexid == 1) && (etypeheid0 == 2)))
            {
                etypenew = 0;
            }
            else if ((etypexid == 1) && (etypeheid0 == 2))
            {
                if (gsl_rng_uniform(r) < .5)
                {
                    etypenew = 0;
                }
                else
                {
                    etypenew = 3;
                }
            }
            else
            {
                etypenew = gsl_rng_uniform_int(r, 4);
            }*/
	        etypenew=gsl_rng_uniform_int(rg, 4);
            /* if (gsl_rng_uniform(r) < g.cdProb) {
                    if (gsl_rng_uniform(r) < 0.5) {etypenew=0;}
                    else {etypenew=3; }
                } 
                else{
                    if (gsl_rng_uniform(r) < 0.5) {etypenew=1;}
                    else {etypenew=2; } 
                }*/
            //CHOOSING RANDOM
            //etypenew=gsl_rng_uniform_int(r,4);

            //else { std::cout << }
            bool drug0 = 0;
            //bool drug1=0;
            /*if ((etypenew==3) ||(etypenew==0) ) {
                    if (gsl_rng_uniform(r) < g.drugProb) {drug0=1;}
                    if (gsl_rng_uniform(r) < g.drugProb) {drug1=1;}
                }*/
            double gbb = g.find_dg(etypenew, etypexid, g.he[g.heidtoindex[xid]].din);
            gbb += g.find_dg(etypeheid0, etypenew, drug0);

            //double e1=g.bend_energy(heindex0) + g.bend_energy(xidindex);
            int x = g.add_monomer(xid, heid0, etypenew);
            if (x > 0)
            {
                int vinid = g.he[heindex0].vin;
                int voutid = g.he[xidindex].vout;
                vector<int> vecupdate;
                vecupdate.push_back(vinid);
                vecupdate.push_back(voutid);
                //double de = (g.stretch_energy(g.heidtoindex[g.Nhelast-2]) + g.bend_energy(g.heidtoindex[g.Nhelast-2]));
                g.update_half_edge(heid0);
                g.update_half_edge(g.he[g.heidtoindex[heid0]].opid);
                g.update_half_edge(xid);
                g.update_half_edge(g.he[g.heidtoindex[xid]].opid);
                g.update_half_edge(g.Nhelast - 1);
                //g.he[g.heidtoindex(g.Nhelast-1)].din=drug1;
                g.update_half_edge(g.Nhelast - 2);
                //g.he[g.heidtoindex[g.Nhelast-2]].din=drug0;
                g.update_boundary();

                
                //g.update_neigh_vertex(vinid);
                //g.update_neigh_vertex(voutid);
                g.update_geometry_vertex(g.vidtoindex[vinid]);
                g.update_normals_vertex(g.vidtoindex[vinid]);
                g.update_excluder_top_vertex(g.vidtoindex[vinid]);
                g.update_geometry_vertex(g.vidtoindex[voutid]);
                g.update_normals_vertex(g.vidtoindex[voutid]);
                g.update_excluder_top_vertex(g.vidtoindex[voutid]);



                // apo/holo state of the new edge (before its stretch energy is evaluated)
                double conf_factor = 1;
                double dg_conf = propose_new_edge_states(g, {g.Nhelast - 2}, conf_factor);
                double de = g.stretch_energy(g.heidtoindex[g.Nhelast - 2]);
                de += dg_conf;
                de += g.dimer_bend_energy(g.heidtoindex[g.Nhelast - 2]) + g.dimer_bend_energy(heindex0);
                de += g.bend_energy(heindex0) + g.bend_energy(xidindex)-e1;

                //std::cout << " crit is " << crit << endl;
                de += gbb - g.mu[etypenew];
                if(debug_sheet==1){
                    std::cout << "Binding free energy: " << gbb << ", chemical potential: " << g.mu[etypenew] << ", total: " << gbb - g.mu[etypenew] << std::endl;
                    if(de<0){
                        std::cout << "Favorable free energy! Found critical nucleus! Press any button to continue..." << std::endl;
                        std::cin.get();
                    }
                }

                /*int vinid=g.he[g.heidtoindex[g.Nhelast - 1]].vin;
                    int vindex0=g.vidtoindex[vinid];
                    
                    if (g.v[vindex0].vneigh.size() > 0)
                    {
                        for (vector<int>::iterator it =g. v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
                        {	
                            g.update_neigh_vertex(*it);
                        }
                    }
                    int voutid=g.he[g.heidtoindex[g.Nhelast - 1]].vout;
                    vindex0=g.vidtoindex[voutid];
                    if (g.v[vindex0].vneigh.size() > 0)
                    {
                        for (vector<int>::iterator it =g. v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
                        {	
                            g.update_neigh_vertex(*it);
                        }
                    }*/

                double crit = exp((-de) / g.T) / 2 * conf_factor;
                int overlapflag = -1;

                /* check overlap */
                for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                {
                    if (g.check_overlap_g(*it) < 0)
                        overlapflag = 1;
                }

                if (gsl_rng_uniform(rg) < crit && overlapflag == -1)
                {
                    // ToDo
                    // update next_previous boundary
                    //std::cout << "00 monomer added"<<endl;
                    g.he[g.heidtoindex[g.Nhelast - 1]].boundary_index = bi;
                    g.v[g.vidtoindex[vin0]].doubleboundary = -1;

                    // if triangle otherside close it
                    if (g.he[g.heidtoindex[g.he[xidindex].previd_boundary]].vin == g.he[g.heidtoindex[g.he[heindex0].nextid_boundary]].vout)
                    {
                        g.set_prev_next(g.he[xidindex].previd_boundary, g.he[heindex0].nextid_boundary, g.Nhelast - 1);
                        g.set_prev_next(g.he[heindex0].nextid_boundary, g.Nhelast - 1, g.he[xidindex].previd_boundary);
                        g.set_prev_next(g.Nhelast - 1, g.he[xidindex].previd_boundary, g.he[heindex0].nextid_boundary);
                        g.Nboundary--;
                    }
                    //std::cout <<"00 added with previous accepted" <<endl;
                    vecupdate.clear();
                    return 1;
                }
                /*deleting the added monomer */
                else
                {

                    int nextid0 = g.he[g.heidtoindex[g.Nhelast - 2]].nextid;
                    int previd0 = g.he[g.heidtoindex[g.Nhelast - 2]].previd;
                    int nextidboundary0 = g.he[g.heidtoindex[g.Nhelast - 1]].nextid_boundary;
                    int previdboundary0 = g.he[g.heidtoindex[g.Nhelast - 1]].previd_boundary;

                    if (nextid0 == -1 || previd0 == -1)
                    {
                        std::cout << "not accepted in add monomer!" << endl;
                        std::exit(-1);
                    }
                    //std::cout << "!!!!!!!" <<endl;
                    int xidindex = g.heidtoindex[xid];
                    if (g.delete_edge(g.he[g.Nhe - 1].id) > 0)
                    {

                        g.he[heindex0].nextid = -1;
                        g.he[xidindex].previd = -1;

                        g.update_half_edge(heid0);
                        g.update_half_edge(g.he[heindex0].opid);
                        g.update_half_edge(xid);
                        g.update_half_edge(g.he[xidindex].opid);

                        // update // update boundary_index

                        g.he[heindex0].boundary_index = bi;
                        g.he[xidindex].boundary_index = bi;
                        g.set_prev_next_boundary(heid0, nextidboundary0);
                        g.set_prev_next_boundary(previdboundary0, xid);
                        g.set_prev_next_boundary(xid, heid0);
//                        std::cout << "updating index after deleting monomer (l 1316)" << std::endl;
                        g.update_index();

                        //std::cout << " MONOMER REMOVED AFTER addition xid2" <<endl;

                        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                        {
                            g.update_neigh_vertex(*it);
                        }

                        //ToDo update next_previous boundary

                        //std::cout <<"00 added with previous not accepted" <<endl;
                        vecupdate.clear();
                        return -1;
                    }
                    else
                    {
                        std::cout << " could not delete_monomer HERE 555";
                        std::exit(-1);
                    }
                }
            }
            else
            {
                //std::cout << "could not add monomer" << endl;
                return -1;
            }
        }
    }
    else if (g.v[g.vidtoindex[g.he[heindex0].vin]].hein.size() < 6 && (g.v[g.vidtoindex[g.he[heindex0].vout]].hein.size()) < 6) //adding dimer
    {
        if(debug_sheet==1){
            std::cout << "Attempting to add dimer" << std::endl;
        }
        if (vin0 >= 0 || vid0 >= 0)
        {
            return (-1);
        }

        //get_dimer_etypes(*etypeheid0,*etypenew1,etypenew2,r);
        if (etypeheid0 == 0)
        {
            if (gsl_rng_uniform(rg) < .5)
            {
                etypenew1 = 1;
                etypenew2 = 2;
            } //ba
            else
            {
                etypenew1 = 0;
                etypenew2 = 0;
            }
        }

        else if (etypeheid0 == 3)
        {
            if (gsl_rng_uniform(rg) < .5)
            {
                etypenew1 = 3;
                etypenew2 = 3;
            } //ba
            else
            {
                etypenew1 = 1;
                etypenew2 = 2;
            }
        }

        else if (etypeheid0 == 1)
        {
            if (gsl_rng_uniform(rg) < .5)
            {
                etypenew1 = 2;
                etypenew2 = 0;
            } //ba
            else
            {
                etypenew1 = 2;
                etypenew2 = 3;
            }
        }

        else if (etypeheid0 == 2)
        {
            if (gsl_rng_uniform(rg) < .5)
            {
                etypenew1 = 0;
                etypenew2 = 1;
            }
            else
            {
                etypenew1 = 3;
                etypenew2 = 1;
            }
        }
        //std::cout << "adding dimer"<<endl;
        // Based on concentration
        /*    if (gsl_rng_uniform(r) < g.cdProb) {
                    if (gsl_rng_uniform(r) < 0.5) {etypenew1=0;}
                    else {etypenew1=3; }
                } 
                else{
                    if (gsl_rng_uniform(r) < 0.5) {etypenew1=1;}
                    else {etypenew1=2; } 

                } 

                if (gsl_rng_uniform(r) < g.cdProb) {
                    if (gsl_rng_uniform(r) < 0.5) {etypenew2=0;}
                    else {etypenew2=3; }
                } 
                else{
                    if (gsl_rng_uniform(r) < 0.5) {etypenew2=1;}
                    else {etypenew2=2; } 

                }*/
        //std::cout << "new types are etypenew1= " <<etypenew1 << " etypenew2 "  << etypenew2<<endl;
        //etypenew1=gsl_rng_uniform_int(r,4);
        //etypenew2=gsl_rng_uniform_int(r,4);

        bool drug1 = 0;
        bool drug2 = 0;
        //bool drug10=0;
        //bool drug20=0;
        /*if ((etypenew1==3) ||(etypenew1==0) ) {
                if (gsl_rng_uniform(r) < g.drugProb) {drug1=1;}
                if (gsl_rng_uniform(r) < g.drugProb) {drug10=1;}
            }
            if ((etypenew2==3) ||(etypenew2==0) ) {
                if (gsl_rng_uniform(r) < g.drugProb) {drug2=1;}
                if (gsl_rng_uniform(r) < g.drugProb) {drug20=1;}
            }*/

        //std::cout << "types " << etype1 <<" " << etype2<<endl;
        //double gbb=g.find_gbb(etypeheid0,etypenew1,etypenew2);
        double gbb = g.find_dg(etypeheid0, etypenew1, drug1);
        gbb += g.find_dg(etypenew1, etypenew2, drug2);
        gbb += g.find_dg(etypenew2, etypeheid0, g.he[heindex0].din);
        if(debug_sheet==1){
            std::cout << "Binding interface type: " << etypeheid0 << "-" << etypenew1 << ", energy 1: " << g.find_dg(etypeheid0, etypenew1, drug1) << std::endl;
            std::cout << "Binding interface type: " << etypenew1 << "-" << etypenew2 << ", energy 2: " << g.find_dg(etypenew1, etypenew2, drug2) << std::endl;
            std::cout << "Binding interface type: " << etypenew2 << "-" << etypeheid0 << ", energy 3: " << g.find_dg(etypenew2, etypeheid0, drug2) << std::endl;
        }
        //if
        //std::cout << "gbb is  " << gbb <<endl;
        double *dis_vector;
        dis_vector= new double[3];
        double dis_new = g.add_dimer(heid0, rg, etypenew1, etypenew2,dis_vector);


        if (dis_new < 0)
        {
            //std::cout << "could not add dimer " << endl;
            return (-1);
        }
        ///else {
        //std::cout << " dimer added , now check if it stays"  <<endl;
        // }


        g.update_half_edge(g.Nhelast - 2);
        //g.he[g.heidtoindex[g.Nhelast-2]].din=drug2; //double check in add_dimer
        g.update_half_edge(g.Nhelast - 1);
        //g.he[g.get_heindex(g.Nhelast - 1)].din=drug20;
        g.update_half_edge(g.Nhelast - 4);
        //g.he[g.get_heindex(g.Nhelast - 4)].din=drug1;
        g.update_half_edge(g.Nhelast - 3);
        //g.he[g.get_heindex(g.Nhelast - 3)].din=drug10;
        g.update_boundary();

        ////std::cout<< "op of edge" << g.Nhelast-2 << " is " << g.he[g.heidtoindex[g.Nhelast-2]].opid<<endl;
        int index2 = g.heidtoindex[g.Nhelast - 2];
        int index4 = g.heidtoindex[g.Nhelast - 4];
        double de = 0;
        // apo/holo states of the 2 new edges (before their stretch energy is evaluated)
        double conf_factor = 1;
        double dg_conf = propose_new_edge_states(g, {g.Nhelast - 4, g.Nhelast - 2}, conf_factor);
        if(debug_sheet==1){
            std::cout << "Total elastic energy: " << g.stretch_energy(index2) + g.dimer_bend_energy(index2) + g.stretch_energy(index4) + g.dimer_bend_energy(index4) + g.bend_energy(heindex0) + g.dimer_bend_energy(heindex0)<< std::endl;
        }
        else{
            de = g.stretch_energy(index2) + g.dimer_bend_energy(index2);
            de += g.stretch_energy(index4) + g.dimer_bend_energy(index4);
            de += g.bend_energy(heindex0) + g.dimer_bend_energy(heindex0);
        }

        /* test !!!!
            if (abs(de-(g.compute_energy()-e11)>0.0000000001))  
            {//std::cout << "in add dimer des don't match"<<endl;
            std::cout<<"de-(g.compute_energy()-e11)" << de-(g.compute_energy()-e11) << endl; 
            std::cout << "e11 "<< e11 <<endl; std::cout << "de "<< de <<endl; 
            std::cout << "g.compute_energy() "<< g.compute_energy() <<endl;  
            std::cout << "g.compute_energy() -e11 "<< g.compute_energy()-e11 <<endl; std::exit(-1);} */

        //**************************
        // gaussian correction
        //**************************
        
        //std::cout << "dis_vector" << dis_vector[0] << " " << dis_vector[1] << " " << dis_vector[2] <<endl;
        
        //std::cout << "pdfs " << gsl_ran_gaussian_pdf(dis_vector[0], g.l_thermal_sigma) << " "<<gsl_ran_gaussian_pdf(dis_vector[1], g.l_thermal_sigma) << " "<< gsl_ran_gaussian_pdf(dis_vector[2], g.l_thermal_kappa) <<endl;
        //std::cout<<"pdfs calac "<<endl;
        
        
       
        //double vp = 1/(gsl_ran_gaussian_pdf(dis_new, g.gaussian_sigma));

        double vp = pow((sqrt(2*M_PI)*g.gaussian_sigma),3)/( exp(-((dis_new*dis_new)/(2*g.gaussian_sigma*g.gaussian_sigma))) );

        de += gbb - (g.mu[etypenew1] + g.mu[etypenew2]);
        de += dg_conf;
        if(debug_sheet==1){
            std::cout << "Total Binding free energy: " << gbb << ", total chemical potential: " << g.mu[etypenew1] + g.mu[etypenew2] << ", total: " << de << std::endl;
            if(de<0){
                std::cout << "Favorable free energy! Found critical nucleus! Press any button to continue..." << std::endl;
                std::cin.get();
            }
        }
        delete[] dis_vector;    

        double crit = 0;
        if (debug_sheet==1){
            crit = exp(-de / g.T);
            std::cout << "vp: " << vp << std::endl;
            std::cout << "log(2vp): " << log(2*vp) << std::endl;
        }
        else{
            crit = 2 * vp * exp(-de / g.T);
        }
        crit *= conf_factor;
        //std::cout << " crit is " << crit << endl;
        int overlapflag = -1;
        //g.update_index();
        g.update_neigh_vertex(g.Nvlast - 1);
        g.update_geometry_vertex(g.vidtoindex[g.Nvlast - 1]);
        g.update_normals_vertex(g.vidtoindex[g.Nvlast - 1]);
        g.update_excluder_top_vertex(g.vidtoindex[g.Nvlast - 1]);
        //if (g.Nhe>190) std::cout<<" in add dimer updating neigh of added vetex"<<endl;
        /* save vecupdate */
        int vindex0 = g.vidtoindex[g.Nvlast - 1];
        vector<int> vecupdate;
        if (g.v[vindex0].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
            {
                //if (g.Nhe>190) std::cout << "neigh of new vertex are" << *it <<endl;
                vecupdate.push_back(*it);
                g.update_neigh_vertex(*it);
            }
        }

        if (g.check_overlap_g(g.Nvlast - 1) < 0)
        {
            overlapflag = 1;
        }

        if (gsl_rng_uniform(rg) < crit && overlapflag == -1) //dimer added
        {
            // ToDo
            // update boundary index
            // update next_previous boundary
            g.he[g.heidtoindex[g.Nhelast - 3]].boundary_index = bi;
            g.he[g.heidtoindex[g.Nhelast - 1]].boundary_index = bi;
            //std::cout << "00 added dimer accepeted" <<endl;
            vecupdate.clear();

            //##############################
            //############# dist add accepted
            /*ofstream myfile;
            myfile.open ("adddist.txt", ios::out | ios::app);
            myfile <<dis_new<<endl;
            myfile.close();*/

            return 2;
        }
        /* removing the added dimer */
        else
        {
            //##############################
            //############# dist add accepted
            /*ofstream myfile;
            myfile.open ("reject_adddist.txt", ios::out | ios::app);
            myfile <<dis_new<<endl;
            myfile.close();*/

            int nextidboundary0 = g.he[g.heidtoindex[g.he[g.heidtoindex[g.he[g.heidtoindex[heid0]].nextid]].opid]].nextid_boundary;
            int previdboundary0 = g.he[g.heidtoindex[g.he[g.heidtoindex[g.he[g.heidtoindex[heid0]].previd]].opid]].previd_boundary;

            if (g.delete_edge(g.Nhelast - 1) < 0)
            {
                std::cout << " could not delete_added_dimer HERE 777";
                std::exit(-1);
            }

//            std::cout << "updating index after deleting dimer (l 1606)" << std::endl;
            g.update_index();
            if (g.delete_edge(g.Nhelast - 3) < 0)
            {
                std::cout << " could not delete_dimer HERE 888";
                std::exit(-1);
            }

//            std::cout << "updating index after deleting dimer pt 2 (l 1614)" << std::endl;
            g.update_index();

            if (g.delete_vertex(g.Nvlast - 1) > 0)
            {
                g.set_prev_next(heid0, -1, -1);

//                std::cout << "updating index after deleting vertex (l 1621)" << std::endl;
                g.update_index();
                /* update neigh of vecupdate*/
                for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                {
                    g.update_neigh_vertex(*it);
                }
                //ToDo
                //update next_ previous boundary
                //update boundary index
                g.he[g.heidtoindex[heid0]].boundary_index = bi;
                g.set_prev_next_boundary(heid0, nextidboundary0);
                g.set_prev_next_boundary(previdboundary0, heid0);

                vecupdate.clear();

                //std::cout << "00 added dimer edges and vertices are deleted" <<endl;
                //heindex0=g.heidtoindex[heid0];
                // MAYBE NOT NEEDED XXX

                //g.update_boundary();
                return 0;
            }
            else
            {
                std::cout << "HERE 1111";
                std::exit(-1);
            }
            //vecupdate.clear();
            //return -1;
        }
    }
    return -1;
}

int MC::attempt_add_monomer_dimer_drug(System &g, int heid0) //!!! Should update with pre_oipen wedge
{
    //std::cout << "in attempt_add_monomer-dimer" <<endl;
    g.update_normals();

    if (g.is_boundary(heid0) < 0)
    {
        std::cout << " cannot add not on the !" << endl;
        std::exit(-1);
    }
    //double gbb=0;

    int etypenew1 = -1;
    int etypenew2 = -1;

    int heindex0 = g.heidtoindex[heid0];
    int etypeheid0 = g.he[heindex0].type;

    int bi = g.he[heindex0].boundary_index;
    //temp test
    if (bi == -1)
    {
        std::cout << "wrong boundary index in add monomer dimer" << endl;
        std::exit(-1);
    }

    //should not add if wedge fusion is possible
    g.update_fusion_pairs_he();

    if (g.he[heindex0].next_wedge_fusion_heid != -1 || g.he[heindex0].prev_wedge_fusion_heid != -1)
    {
        return -1;
    }
    //monomer with next

    //if (g.he[heindex0].nextid!=-1 && g.he[heindex0].previd!=-1) {std::cout <<" wrong not on boundary" <<endl; std::exit(-1); }
    //int xid = -1;

    int vid0 = g.is_bond_out_boundary(heid0);
    int vin0 = g.is_bond_in_boundary(heid0);
    //adding monomer  with previous
    
    if (g.v[g.vidtoindex[g.he[heindex0].vin]].hein.size() < 6 && (g.v[g.vidtoindex[g.he[heindex0].vout]].hein.size()) < 6) //adding dimer
    {
        if (vin0 >= 0 || vid0 >= 0)
        {
            return (-1);
        }

        //get_dimer_etypes(*etypeheid0,*etypenew1,etypenew2,r);
        

        if (etypeheid0 == 3 )
            {
                etypenew1 = 3;
                etypenew2 = 3;
            } 
        
        if (etypeheid0 == 0)
            {
                etypenew1 = 0;
                etypenew2 = 0;
            }
        else{
            return(-1);
        }
        

        

        
        //std::cout << "adding dimer"<<endl;
        // Based on concentration
        /*    if (gsl_rng_uniform(r) < g.cdProb) {
                    if (gsl_rng_uniform(r) < 0.5) {etypenew1=0;}
                    else {etypenew1=3; }
                } 
                else{
                    if (gsl_rng_uniform(r) < 0.5) {etypenew1=1;}
                    else {etypenew1=2; } 

                } 

                if (gsl_rng_uniform(r) < g.cdProb) {
                    if (gsl_rng_uniform(r) < 0.5) {etypenew2=0;}
                    else {etypenew2=3; }
                } 
                else{
                    if (gsl_rng_uniform(r) < 0.5) {etypenew2=1;}
                    else {etypenew2=2; } 

                }*/
        //std::cout << "new types are etypenew1= " <<etypenew1 << " etypenew2 "  << etypenew2<<endl;
        //etypenew1=gsl_rng_uniform_int(r,4);
        //etypenew2=gsl_rng_uniform_int(r,4);

        bool drug1 = 0;
        bool drug2 = 0;
        //bool drug10=0;
        //bool drug20=0; 
        /*if ((etypenew1==3) ||(etypenew1==0) ) {
                if (gsl_rng_uniform(r) < g.drugProb) {drug1=1;}
                if (gsl_rng_uniform(r) < g.drugProb) {drug10=1;}
            }
            if ((etypenew2==3) ||(etypenew2==0) ) {
                if (gsl_rng_uniform(r) < g.drugProb) {drug2=1;}
                if (gsl_rng_uniform(r) < g.drugProb) {drug20=1;}
            }*/

        //std::cout << "types " << etype1 <<" " << etype2<<endl;
        //double gbb=g.find_gbb(etypeheid0,etypenew1,etypenew2);
        drug2 = 1; //This is the drug at the solution-phase dimer-dimer interface
        double gbb = g.find_dg(etypeheid0, etypenew1, drug1);
        gbb += g.find_dg(etypenew1, etypenew2, drug2);
        gbb += g.find_dg(etypenew2, etypeheid0, g.he[heindex0].din);
        //if
        //std::cout << "gbb is  " << gbb <<endl;
        double *dis_vector;
        dis_vector= new double[3];
        double dis_new = g.add_dimer(heid0, rg, etypenew1, etypenew2,dis_vector);


        if (dis_new < 0)
        {
            //std::cout << "could not add dimer " << endl;
            return (-1);
        }
        ///else {
        //std::cout << " dimer added , now check if it stays"  <<endl;
        // }


        g.update_half_edge(g.Nhelast - 2);
        g.he[g.heidtoindex[g.Nhelast-2]].din=drug2; //double check in add_dimer
        g.update_half_edge(g.Nhelast - 1);
        //g.he[g.get_heindex(g.Nhelast - 1)].din=drug20;
        g.update_half_edge(g.Nhelast - 4);
        g.he[g.heidtoindex[g.Nhelast - 4]].din=drug1;
        g.update_half_edge(g.Nhelast - 3);
        //g.he[g.get_heindex(g.Nhelast - 3)].din=drug10;
        g.update_boundary();

        ////std::cout<< "op of edge" << g.Nhelast-2 << " is " << g.he[g.heidtoindex[g.Nhelast-2]].opid<<endl;
        int index2 = g.heidtoindex[g.Nhelast - 2];
        int index4 = g.heidtoindex[g.Nhelast - 4];
        double de = 0;
        // apo/holo states of the 2 new edges (before their stretch energy is evaluated)
        double conf_factor = 1;
        double dg_conf = propose_new_edge_states(g, {g.Nhelast - 4, g.Nhelast - 2}, conf_factor);
        if(debug_sheet!=1){
            de = g.stretch_energy(index2) + g.dimer_bend_energy(index2);
            de += g.stretch_energy(index4) + g.dimer_bend_energy(index4);
            de += g.bend_energy(heindex0) + g.dimer_bend_energy(heindex0);
        }

        /* test !!!!
            if (abs(de-(g.compute_energy()-e11)>0.0000000001))  
            {//std::cout << "in add dimer des don't match"<<endl;
            std::cout<<"de-(g.compute_energy()-e11)" << de-(g.compute_energy()-e11) << endl; 
            std::cout << "e11 "<< e11 <<endl; std::cout << "de "<< de <<endl; 
            std::cout << "g.compute_energy() "<< g.compute_energy() <<endl;  
            std::cout << "g.compute_energy() -e11 "<< g.compute_energy()-e11 <<endl; std::exit(-1);} */

        //**************************
        // gaussian correction
        //**************************
        
        //std::cout << "dis_vector" << dis_vector[0] << " " << dis_vector[1] << " " << dis_vector[2] <<endl;
        
        //std::cout << "pdfs " << gsl_ran_gaussian_pdf(dis_vector[0], g.l_thermal_sigma) << " "<<gsl_ran_gaussian_pdf(dis_vector[1], g.l_thermal_sigma) << " "<< gsl_ran_gaussian_pdf(dis_vector[2], g.l_thermal_kappa) <<endl;
        //std::cout<<"pdfs calac "<<endl;
        
        
       
        //double vp = 1/(gsl_ran_gaussian_pdf(dis_new, g.gaussian_sigma));

        double vp = pow((sqrt(2*M_PI)*g.gaussian_sigma),3)/( exp(-((dis_new*dis_new)/(2*g.gaussian_sigma*g.gaussian_sigma))) );

        de += gbb - (g.mu[etypenew1] + g.mu[etypenew2]);
        de += dg_conf;
        delete[] dis_vector;    
        double crit = 2 * vp * exp(-de / g.T) * conf_factor;
        //std::cout << " crit is " << crit << endl;
        int overlapflag = -1;
        //g.update_index();
        g.update_neigh_vertex(g.Nvlast - 1);
        g.update_geometry_vertex(g.vidtoindex[g.Nvlast - 1]);
        g.update_normals_vertex(g.vidtoindex[g.Nvlast - 1]);
        g.update_excluder_top_vertex(g.vidtoindex[g.Nvlast - 1]);
        //if (g.Nhe>190) std::cout<<" in add dimer updating neigh of added vetex"<<endl;
        /* save vecupdate */
        int vindex0 = g.vidtoindex[g.Nvlast - 1];
        vector<int> vecupdate;
        if (g.v[vindex0].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
            {
                //if (g.Nhe>190) std::cout << "neigh of new vertex are" << *it <<endl;
                vecupdate.push_back(*it);
                g.update_neigh_vertex(*it);
            }
        }

        if (g.check_overlap_g(g.Nvlast - 1) < 0)
        {
            overlapflag = 1;
        }

        if (gsl_rng_uniform(rg) < crit && overlapflag == -1) //dimer added
        {
            //std::cout << "Added drug-bound dimer" << endl;
            // ToDo
            // update boundary index
            // update next_previous boundary
            g.he[g.heidtoindex[g.Nhelast - 3]].boundary_index = bi;
            g.he[g.heidtoindex[g.Nhelast - 1]].boundary_index = bi;
            g.Nd++;
            //if(drug2==1){g.Nd++;}
            //std::cout << "00 added dimer accepeted" <<endl;
            vecupdate.clear();

            //##############################
            //############# dist add accepted
            /*ofstream myfile;
            myfile.open ("adddist.txt", ios::out | ios::app);
            myfile <<dis_new<<endl;
            myfile.close();*/

            return 2;
        }
        /* removing the added dimer */
        else
        {
            //##############################
            //############# dist add accepted
            /*ofstream myfile;
            myfile.open ("reject_adddist.txt", ios::out | ios::app);
            myfile <<dis_new<<endl;
            myfile.close();*/

            int nextidboundary0 = g.he[g.heidtoindex[g.he[g.heidtoindex[g.he[g.heidtoindex[heid0]].nextid]].opid]].nextid_boundary;
            int previdboundary0 = g.he[g.heidtoindex[g.he[g.heidtoindex[g.he[g.heidtoindex[heid0]].previd]].opid]].previd_boundary;
            g.he[g.heidtoindex[g.Nhelast-2]].din=0;
            //g.Nd--;
            if (g.delete_edge(g.Nhelast - 1) < 0)
            {
                std::cout << " could not delete_added_dimer HERE 777";
                std::exit(-1);
            }

//            std::cout << "updating index after deleting dimer with drug (l 1902)" << std::endl;
            g.update_index();
            if (g.delete_edge(g.Nhelast - 3) < 0)
            {
                std::cout << " could not delete_dimer HERE 888";
                std::exit(-1);
            }

//            std::cout << "updating index after deleting dimer with drug, pt2 (l 1910)" << std::endl;
            g.update_index();

            if (g.delete_vertex(g.Nvlast - 1) > 0)
            {
                g.set_prev_next(heid0, -1, -1);

//                std::cout << "updating index after deleting vertex in dimer with drug (l 1917)" << std::endl;
                g.update_index();
                /* update neigh of vecupdate*/
                for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                {
                    g.update_neigh_vertex(*it);
                }
                //ToDo
                //update next_ previous boundary
                //update boundary index
                g.he[g.heidtoindex[heid0]].boundary_index = bi;
                g.set_prev_next_boundary(heid0, nextidboundary0);
                g.set_prev_next_boundary(previdboundary0, heid0);

                vecupdate.clear();

                //std::cout << "00 added dimer edges and vertices are deleted" <<endl;
                //heindex0=g.heidtoindex[heid0];
                // MAYBE NOT NEEDED XXX

                //g.update_boundary();
                return 0;
            }
            else
            {
                std::cout << "HERE 1111";
                std::exit(-1);
            }
            //vecupdate.clear();
            //return -1;
        }
    }
    return -1;
}

int MC::attempt_remove_monomer_dimer(System &g, int heid0) /* 102220 THIS NEEDS UPDATE -> MOVE GEOMETRY TO geometry! */
{
    //std::cout << "in attempt_remove_monomer_dimer" << endl;
    //std::cout << "Nd is " <<g.Nd <<endl;

    if (!(g.is_boundary(heid0) > 0))
    {
        std::cout << "not on boundary cannot remove" << endl;
        std::exit(-1);
    }

    g.update_half_edge(heid0);
    int heindex0 = g.heidtoindex[heid0]; // index of this edge
    //int heid0type=g.he[heindex0].type;
    // heid0 being on the boundary only guarantees ONE of nextid/previd is -1
    // (see is_boundary); the other may be a real lateral bending-energy
    // partner -- heid0.nextid!=-1 means dimer_bend_energy(heindex0) itself
    // is already nonzero (computed from heid0's own nextid), while
    // heid0.previd!=-1 means the edge AT heid0.previd has heid0 as ITS OWN
    // nextid, so IT (not heid0) carries the nonzero dimer_bend_energy.
    // Previously excluded outright; now handled below by including whichever
    // side applies in gbb/de and clearing the reciprocal reference once
    // heid0 is deleted (same reasoning as heid_prev_boundary's own
    // entanglement, handled further down in the "remove dimer with next"
    // branch).
    int heid0_selfnext = g.he[heindex0].nextid; // -1 unless heid0 itself has a real bending partner via nextid
    int heid0_selfprev = g.he[heindex0].previd;  // -1 unless heid0 itself has a real bending partner via previd

    int bi = g.he[heindex0].boundary_index;
    if (bi == -1)
    {
        std::cout << "Error in boundary index in remove_monomer_dimer" << endl;
        std::exit(-1);
    }

    g.update_half_edge(g.he[heindex0].opid);

    int heopindex0 = g.heidtoindex[g.he[heindex0].opid]; // indexd of opposite edge
    int optype = g.he[heopindex0].type;
    int nextopid0 = g.he[heopindex0].nextid; // id of next of opposite edge
    int prevopid0 = g.he[heopindex0].previd;
    //std::cout << " nextopid0 " << nextopid0 << " prevopid0 " <<prevopid0 <<endl;
    if ((nextopid0 == -1) || (prevopid0 == -1))
    {
        // heid0's own opposite isn't part of a complete closed face either
        // (both nextid and previd need to be real for it to have one) --
        // removal isn't well-defined via this edge at all (neither the
        // "delete monomer" nor "delete dimer" logic below has a face to
        // work from). On a heavily eroded remnant this can genuinely
        // happen for a boundary edge picked at random (matches the
        // "LBF 3/6/26" precedent further down in this function: reject
        // the move, don't kill the whole simulation over an edge that
        // just isn't removable this way right now).
        if(debug_dimer_drug_removal==1) std::cout << "wrong geometry, no complete face on opposite side -- rejecting" << endl;
        return -1;
    }
    int nextopindex0 = g.heidtoindex[nextopid0]; // id of prev of opposite edge
    int prevopindex0 = g.heidtoindex[prevopid0];
    int opnexttype = g.he[nextopindex0].type;
    int opprevtype = g.he[prevopindex0].type;

    if(debug_dimer_drug_removal==1){
        std::cout << "are drugs bound?" << std::endl;
        for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++){
    
            std::cout << it->din << std::endl;
        }
    } 

    g.update_boundary();

    
    int heid_prev_boundary = g.he[nextopindex0].opid; // now back to this side // ToDo this should be previd_boundary
    int heid_next_boundary = g.he[prevopindex0].opid; // after vertex // ToDo this should be nextid_boundary
    int heid_prev_boundary2 = g.he[heindex0].previd_boundary;
    int heid_next_boundary2 = g.he[heindex0].nextid_boundary;
    //std::cout << "compare: " << heid_prev_boundary << " vs " << heid_prev_boundary2 << "; " << heid_next_boundary << " vs " << heid_next_boundary2 << std::endl;
    //the following lines cause an error in new_vertex_edge
    //heid_prev_boundary = g.he[heindex0].previd_boundary;
    //heid_next_boundary = g.he[heindex0].nextid_boundary;

    double gbb = 0;

    // remove monomer
    // first try remove monomer, if the edge is not a wedge, remove dimer
    if (g.is_boundary(heid_prev_boundary) < 0 && g.is_boundary(heid_next_boundary) < 0)
    {
    /*
    std::cout << "TEST feb 19" << std::endl;
    std::cout << g.is_vboundary(g.he[nextopindex0].vout) << std::endl;
    std::cout << g.Nboundary << std::endl;
    std::cout << g.v[g.vidtoindex[g.he[heindex0].vout]].doubleboundary << std::endl;
    std::cout << g.v[g.vidtoindex[g.he[heindex0].vin]].doubleboundary << std::endl;
    std::cout << "end test" << std::endl;
    */
     if (test_monomer_removal==1 || ((g.is_vboundary(g.he[nextopindex0].vout) < 0 || g.Nboundary != 1) && \
       (g.v[g.vidtoindex[g.he[heindex0].vout]].doubleboundary==-1 && g.v[g.vidtoindex[g.he[heindex0].vin]].doubleboundary==-1 ) ))// if Nboundary>0 allow for double boundary;
    {                                                                                                                               //delete monomer
        if(debug_dimer_drug_removal==1) std::cout << "in deleting monomer" <<endl;
        //if (g.is_vboundary(g.he[g.heidtoindex[nextopid0]].vout) > 0) { std::cout << "v on boundary wrong geometry!"<<endl; std::exit(-1);}
        
        

        //Check if drug is bound to selected half edge OR to the other interface
        //Problem is, which one is the "surface" interface?
        //It's heopnext
        if(g.he[heopindex0].din==1 || g.he[nextopindex0].din==1)
        {
            if(debug_dimer_drug_removal==1) std::cout << "Drug bound to heop or next op. Skipping" << std::endl;
            return (-1);
        }
        if (creates_dangling_dimer(g, {heid0, g.he[heindex0].opid}, std::set<int>(), -1))
            return (-1); // never leave a vertex with a single dimer

        double de = -(g.stretch_energy(heindex0));
        int nextboundary0 = g.he[heindex0].nextid_boundary;
        int prevboundary0 = g.he[heindex0].previd_boundary;
        // heid0 itself may carry a real lateral bending-energy partner (see
        // heid0_selfnext/heid0_selfprev at the top of this function) --
        // include it here since heid0 is deleted in this branch too.
        if (heid0_selfprev != -1) { de -= g.dimer_bend_energy(g.heidtoindex[heid0_selfprev]); }
        if (heid0_selfnext != -1) { de -= g.dimer_bend_energy(heindex0); }
        de -= (g.dimer_bend_energy(heopindex0) + g.dimer_bend_energy(prevopindex0));
        //de -= g.bend_energy(nextopindex0) + g.bend_energy(prevopindex0); //g.monomer_energy(heid0);

        gbb += g.find_dg(opprevtype, optype, g.he[heopindex0].din);
        gbb += g.find_dg(optype, opnexttype, g.he[nextopindex0].din);

        de -= (gbb - g.mu[g.he[heindex0].type]);
        de -= conf_free_energy(g, {heid0});
        double crit = 2 * exp(-de / g.T); ///(2.0*g.z*g.K*g.K*g.K);
        if(debug_dimer_drug_removal==1){
            crit = 1.0;
            std::cout << "In monomer remove" << std::endl;
        }

        if (g.Test_assembly == 1)
        {
            std::cout << "crit is " << crit << endl;
            crit = 1;
        }
        if (gsl_rng_uniform(rg) < crit)
        {
            //g.Nd-=g.he[heopindex0].din;
            //g.Nd-=g.he[heindex0].din;
            //std::cout << "REMOVING MONOMER two drugs removed " << g.he[heopindex0].din + g.he[heindex0].din <<endl;

            //std::cout << "de is" <<de <<endl;
            //std::cout << "crit is  " << crit <<endl;
            //if ( g.he[heindex0].previd!=-1) {g.he[g.get_heindex(g.he[heindex0].previd)].nextid=-1;}
            //if (g.he[heindex0].nextid!=-1) {g.he[g.get_heindex(g.he[heindex0].nextid)].previd=-1; }
            //std::cout << "g.he[heopindex0].previ " << g.he[heopindex0].previd <<endl;
            //std::cout << "g.he[prevopindex0].nextid " << g.he[prevopindex0].nextid <<endl;
            //std::cout << "g.he[heopindex0].nextid " << g.he[heopindex0].nextid <<endl;
            //std::cout << "g.he[nextopindex0].previd" << g.he[nextopindex0].previd <<endl;
            if (g.he[heopindex0].previd != -1)
            {
                g.he[prevopindex0].nextid = -1;
            }
            if (g.he[heopindex0].nextid != -1)
            {
                g.he[nextopindex0].previd = -1;
            }

            //ToDo -> Done
            //update new edges boundary index
            //update new edges nex_boundary
            g.he[nextopindex0].boundary_index = bi;
            g.he[prevopindex0].boundary_index = bi;

            g.set_prev_next_boundary(nextopid0, prevopid0);
            g.set_prev_next_boundary(prevboundary0, nextopid0);
            g.set_prev_next_boundary(prevopid0, nextboundary0);

            if (g.is_vboundary(g.he[nextopindex0].vout) > 0)
                g.v[g.vidtoindex[g.he[nextopindex0].vout]].doubleboundary = 1;

            int vidin = g.he[heindex0].vin;
            int vidout = g.he[heindex0].vout;

            int x = g.delete_edge(heid0);
            //g.update_edge();_

            if (x < 0)
            {
                std::cout << "could not delete " << endl;
                std::exit(-1);
            }
            //

            //g.set_prev_next(nextopid0, -1, prevopid0);
            //g.set_prev_next(prevopid0, nextopid0, -1);
            //std::cout << "00 monomer removed" <<endl;
            //std::cout << " 004 g.Nd is " <<g.Nd<<endl;
//            std::cout << "updating index after removing monomer (l 2092)" << std::endl;
            g.update_index();
            // heid0 is gone; clear whichever reciprocal reference it had
            // (see heid0_selfnext/heid0_selfprev above).
            if (heid0_selfnext != -1)
            {
                g.he[g.heidtoindex[heid0_selfnext]].previd = -1;
            }
            if (heid0_selfprev != -1)
            {
                g.he[g.heidtoindex[heid0_selfprev]].nextid = -1;
            }
            g.update_neigh_vertex(vidin);
            g.update_neigh_vertex(vidout);

            //std::cout << " 005 g.Nd is " <<g.Nd<<endl;

            return 1;
        }
        else
        {
            //std::cout << " remove monomer not accepted  " << endl;
            //g.add_monomer(nextopid0, prevopid0,optype);

            return -1;
        }
    }
    }
            else // edge is not wedge so remove dimer //with previous or next
    {

        //Reject if any drugs are bound within triangle
        if ( g.he[heopindex0].din == 1 || g.he[nextopindex0].din==1 || g.he[prevopindex0].din==1)
        {
            //std::cout << " din=1 "<<endl;
            if(debug_dimer_drug_removal==1) std::cout << "Drug bound to inner triangle. Skipping." << std::endl;
            return (-1);
        }

        int heindex_prev_boundary = g.heidtoindex[heid_prev_boundary];
        int heindex_next_boundary = g.heidtoindex[heid_next_boundary];
        //double *vco=new double[3];
        //remove dimer
        // heid_prev_boundary.previd!=-1 means it's laterally bonded to
        // another edge (xid below) rather than being fully free-standing --
        // previously excluded here entirely (forcing a fall-through to the
        // "remove dimer with previous" branch below, which checks the wrong
        // vertex for exclusivity in that case and rejects). The commented-out
        // block a few lines down (gbb+=find_dg(...); de-=dimer_bend_energy(xindex);)
        // shows this was a recognized, half-drafted gap. Handled properly
        // now: xid's own contribution is added to gbb/de below, and its
        // stale nextid reference into heid_prev_boundary (which this move
        // deletes) is cleared once the deletion is complete.
        if (g.is_boundary(heid_prev_boundary) > 0 && g.v[g.vidtoindex[g.he[heindex0].vin]].doubleboundary==-1) //delete dimer this and next (inside)(nextopindex) / this and prev (on boundary)  there should be nno bonds between this and previous
        {
            int xid_extra = g.he[heindex_prev_boundary].previd; // -1 unless heid_prev_boundary is laterally bonded
            //std::cout << "00 remove dimer with next (previd_boundary) "<<endl;  //remove this and previd_boundary=heid_prev_boundary
            if (g.he[heindex_prev_boundary].din == 1 || g.he[nextopindex0].din == 1)
            {
            if(debug_dimer_drug_removal==1) std::cout << "Drug bound to prev boundary or next op. Skipping" << std::endl;
                return (-1);
            } //NOREMOVAL DRUG

            // int yid=g.he[heindex0].nextid;
            int vi = g.he[heopindex0].vout;

            //Reject moves that attempt to remove dimers with more than one vertex
            int still_in_vout = check_vid_in_vout(g, vi);
            if(still_in_vout>2){
                std::cout << "Rejecting attempt to remove dimer where vertex is shared by others" << std::endl;
                return (-1);
            }
            if (creates_dangling_dimer(g, {heid0, g.he[heindex0].opid, heid_prev_boundary, g.he[g.heidtoindex[heid_prev_boundary]].opid}, std::set<int>(), -1))
                return (-1); // never leave a vertex with a single dimer

            //gbb+= g.find_gbb(optype,opnexttype,opprevtype); //whole triangle
            gbb += g.find_dg(optype, opnexttype, g.he[g.heidtoindex[nextopid0]].din);
            gbb += g.find_dg(opnexttype, opprevtype, g.he[prevopindex0].din);
            gbb += g.find_dg(opprevtype, optype, g.he[heopindex0].din);

            double de = 0;
            if(debug_sheet!=1){
                de = -(g.stretch_energy(heindex0) + g.stretch_energy(g.heidtoindex[heid_prev_boundary]));
                de -= g.bend_energy(g.heidtoindex[heid_next_boundary]);
                de -= (g.dimer_bend_energy(heopindex0));
                de -= (g.dimer_bend_energy(nextopindex0) + g.dimer_bend_energy(prevopindex0));
            }

            // heid_prev_boundary is laterally bonded to xid_extra (xid_extra
            // is its "previous" neighbor -- see is_bond_in_boundary): that
            // bond's binding and bending contributions disappear along with
            // heid_prev_boundary, so they must be included here too.
            if (xid_extra != -1)
            {
                int xindex_extra = g.heidtoindex[xid_extra];
                gbb += g.find_dg(g.he[xindex_extra].type, g.he[heindex_prev_boundary].type, g.he[heindex_prev_boundary].din);
                de -= g.dimer_bend_energy(xindex_extra);
            }
            // Same for heid0's own lateral bond, if any (heid0_selfnext/
            // heid0_selfprev, from the top of this function) -- heid0 is
            // deleted in this branch too.
            if (heid0_selfnext != -1)
            {
                gbb += g.find_dg(g.he[heindex0].type, g.he[g.heidtoindex[heid0_selfnext]].type, g.he[g.heidtoindex[heid0_selfnext]].din);
                de -= g.dimer_bend_energy(heindex0);
            }
            if (heid0_selfprev != -1)
            {
                int pindex_extra = g.heidtoindex[heid0_selfprev];
                gbb += g.find_dg(g.he[pindex_extra].type, g.he[heindex0].type, g.he[heindex0].din);
                de -= g.dimer_bend_energy(pindex_extra);
            }

            
            /* test !!!!
                if (abs(de-(g.compute_energy()-e11)>0.0000000001)) 
                {//std::cout << "in remove dimer 111 des don't match" << de-(g.compute_energy()-e11) << endl; 
                std::cout << "e11 "<< e11 <<endl; std::cout << "de "<< de <<endl; std::cout << "g.compute_energy() "<< g.compute_energy() <<endl;  
                std::cout << "g.compute_energy() -e11 "<< g.compute_energy()-e11 <<endl; std::exit(-1);} */

            de -= (gbb - (g.mu[g.he[heindex0].type] + g.mu[g.he[heindex_prev_boundary].type]));
            de -= conf_free_energy(g, {heid0, heid_prev_boundary});
            //
            //**************************
            // gaussian correction
            //**************************
            double *tempv1 = new double[3];
            //double *dis_vector=new double[3];
            int heidtemp=g.he[nextopindex0].nextid;
            int dov = g.new_vertex_edge(g.heidtoindex[heidtemp], tempv1,g.he[heopindex0].type); // heopindex0 = g.heidtoindex[g.he[g.heidtoindex[heidtemp]].nextid]
            if(dov==-1)
            {
                delete[] tempv1;
                return -1;
            }
            //std::cout<<"tmpv1 "<< tempv1[0] <<" "<<tempv1[1] <<" "<<tempv1[2] <<" "<<endl;
            double dis_new=veclen(tempv1,g.v[g.vidtoindex[vi]].co);
            //std::cout<<dis_new << " " << isnan(dis_new)<<endl;
            //if (isnan(dis_new)) std::exit(-1);
            //subvec(tempv1,g.v[g.vidtoindex[vi]].co,dis_vector);
            //double dis_new=g.find_project_dist_axes(g.heidtoindex[heidtemp], tempv1, g.v[g.vidtoindex[vi]].co , dis_vector );
            //############# dist remove
            /*ofstream myfile;
            myfile.open ("removedist.txt", ios::out | ios::app);
            myfile <<dis_new<<endl;
            myfile.close();*/
            //std::cout<<x<<endl;
            delete[] tempv1;
            //double vp = 1/(gsl_ran_gaussian_pdf(dis_new, g.gaussian_sigma));
            double crit = 0;
            if (debug_sheet==1){
                crit = exp(-de / g.T);
            }
            else{
                double vp = pow((sqrt(2*M_PI)*g.gaussian_sigma),3)/( exp(-((dis_new*dis_new)/(2*g.gaussian_sigma*g.gaussian_sigma))) );
                crit = exp(-de / g.T) / (2 * vp);
            }
            if (gsl_rng_uniform(rg) < crit) //delete dimer this and next (inside)(nextopindex) / this and prev (on boundary)
            {
                int nextidboundary0 = g.he[g.heidtoindex[heid0]].nextid_boundary;
                int previdboundary0 = g.he[g.heidtoindex[heid_prev_boundary]].previd_boundary;

                vector<int> vecupdate;
                if (g.v[g.vidtoindex[vi]].vneigh.size() > 0)
                {
                    for (vector<int>::iterator it = g.v[g.vidtoindex[vi]].vneigh.begin(); it != g.v[g.vidtoindex[vi]].vneigh.end(); ++it)
                    {
                        vecupdate.push_back(*it);
                    }
                }
                //std::cout << " 006 g.Nd is " <<g.Nd<<endl;

                //WITHDRUG No removal
                //g.Nd-=g.he[heindex0].din;
                //g.Nd-=g.he[heopindex0].din;
                //g.Nd-=g.he[heindex_prev_boundary].din;
                //g.Nd-=g.he[nextopindex0].din;

                //std::cout << "REMOVING DIMER four drugs removed " << g.he[heopindex0].din + g.he[heindex0].din +  g.he[heindex_prev_boundary].din + g.he[nextopindex0].din<<endl;
                //std::cout << "removing heid0 and heid_prev_boundary " << heid0 <<" " << heid_prev_boundary <<endl;
                int success = g.delete_edge(heid0);
                if (success < 0)
                {
                    std::cout << "!!!" << endl;
                    std::exit(-1);
                }
//                std::cout << "updating index after removing dimer (l 2216)" << std::endl;
                g.update_index();
                success = g.delete_edge(heid_prev_boundary); // next of op
                if (success < 0)
                {
                    std::cout << "!!!" << endl;
                    std::exit(-1);
                }
//                std::cout << "updating index after removing dimer, pt 2 (l 2224)" << std::endl;
                g.update_index();
                int x = g.delete_vertex(vi);
                if (x < 0)
                {
                    std::cout << "Error deleting vertex" << std::endl;
                    std::exit(-1);
                }

                g.set_prev_next(prevopid0, -1, -1); //prev of op
                g.he[g.heidtoindex[prevopid0]].boundary_index = bi;
                g.set_prev_next_boundary(prevopid0, nextidboundary0);
                g.set_prev_next_boundary(previdboundary0, prevopid0);
                //update new edges nex_boundary

//                std::cout << "updating index after removing vertex in remove dimer (l 2238)" << std::endl;
                g.update_index();
                // heid_prev_boundary is gone; clear xid_extra's now-stale
                // reference to it (see the energy accounting above).
                if (xid_extra != -1)
                {
                    g.he[g.heidtoindex[xid_extra]].nextid = -1;
                }
                // heid0 is gone too; clear its own reciprocal reference.
                if (heid0_selfnext != -1)
                {
                    g.he[g.heidtoindex[heid0_selfnext]].previd = -1;
                }
                if (heid0_selfprev != -1)
                {
                    g.he[g.heidtoindex[heid0_selfprev]].nextid = -1;
                }
                for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                {
                    g.update_neigh_vertex(*it);
                }

                //ToDo
                //update new edges boundary index

                //std::cout << "00 remove dimer with next accepted "<<endl;
                vecupdate.clear();
                return 2;
            }
            // no need for anything if removal cannot happen
            else
            {
                //std::cout << "00 remove dimer with previous not accepted "<<endl;
                return 0;
            }
        }
        else if (g.is_boundary(heid_next_boundary) > 0 && g.he[heindex_next_boundary].nextid == -1) //delete dimer this and previous (inside)(prevopindex) / this and next (on boundary) there should be no bonds between next_boudary and its next
        {                                                                 //delete dimer this and prev

            //std::cout << "00 remove dimer with previous (heid_next_boundary) "<<endl; //with opid_boundary=heid_next_boundary
            //if (g.he[g.heidtoindex[heid_next_boundary]].din==1) return -1;
            //if (g.he[heindex_next_boundary].din==1 || g.he[g.heidtoindex[prevopid0]].din==1 ) { return(-1);} //WITHDRUG no removal
            if (g.he[heindex_next_boundary].din == 1 || g.he[prevopindex0].din == 1)
            {
                return (-1);
            } //NOREMOVAL DRUG
            
            int vi = g.he[heopindex0].vin; //this should be the vout of heid0
            //std::cout << "Check: should be equal: " << vi << " " << g.he[heindex0].vout << std::endl;
            //Reject moves that attempt to remove dimers with more than one vertex
            int still_in_vout = check_vid_in_vout(g, vi);
            if(still_in_vout>2){
                std::cout << "Rejecting attempt to remove dimer where vertex is shared by others" << std::endl;
                return (-1);
            }
            if (creates_dangling_dimer(g, {heid0, g.he[heindex0].opid, heid_next_boundary, g.he[g.heidtoindex[heid_next_boundary]].opid}, std::set<int>(), -1))
                return (-1); // never leave a vertex with a single dimer

            //gbb+= g.find_gbb(optype,opnexttype,opprevtype); //whole triangle
            gbb += g.find_dg(optype, opnexttype, g.he[g.heidtoindex[nextopid0]].din);
            gbb += g.find_dg(opnexttype, opprevtype, g.he[g.heidtoindex[prevopid0]].din);
            gbb += g.find_dg(opprevtype, optype, g.he[heopindex0].din);
            double de = -(g.stretch_energy(heindex0) + g.stretch_energy(g.heidtoindex[heid_next_boundary]));
            de -= g.bend_energy(g.heidtoindex[heid_prev_boundary]);

            de -= (g.dimer_bend_energy(heopindex0));
            de -= (g.dimer_bend_energy(g.heidtoindex[nextopid0]) + g.dimer_bend_energy(g.heidtoindex[prevopid0]));

            de -= (gbb - (g.mu[g.he[heindex0].type] + g.mu[g.he[heindex_next_boundary].type]));
            de -= conf_free_energy(g, {heid0, heid_next_boundary});

            //**************************
            // gaussian correction
            //**************************
            double *tempv1 = new double[3];
            //double *dis_vector=new double[3];
            int heidtemp=g.he[heopindex0].nextid;
            int dov = g.new_vertex_edge(g.heidtoindex[heidtemp], tempv1,g.he[prevopindex0].type); // prevopindex = ? g.heidtoindex[g.he[g.heidtoindex[heidtemp]].nextid]
            if(dov==-1)
            {
                delete[] tempv1;
                return -1;
            }
            double dis_new=veclen(tempv1,g.v[g.vidtoindex[vi]].co);
            //std::cout<<"tmpv1 "<< tempv1[0] <<" "<<tempv1[1] <<" "<<tempv1[2] <<" "<<endl;
            //std::cout<<dis_new << " " << isnan(dis_new)<<endl;
            if (isnan(dis_new)){
                std::cout << "error: nan" << std::endl;
                std::exit(-1);
            }
            //subvec(tempv1,g.v[g.vidtoindex[vi]].co,dis_vector);
            // dis_new=g.find_project_dist_axes(g.heidtoindex[heidtemp], tempv1, g.v[g.vidtoindex[vi]].co , dis_vector );
            //############# dist remove
            /*ofstream myfile;
            myfile.open ("removedist.txt", ios::out | ios::app);
            myfile <<dis_new<<endl;
            myfile.close();*/
            //std::cout<<x<<endl;
            delete[] tempv1;

            //double vp = 1/(gsl_ran_gaussian_pdf(dis_new, g.gaussian_sigma));

            double vp = pow((sqrt(2*M_PI)*g.gaussian_sigma),3)/( exp(-((dis_new*dis_new)/(2*g.gaussian_sigma*g.gaussian_sigma))) );

            double crit = exp(-de / g.T) / (2 * vp);
            //delete[] dis_vector;
            //std::cout << " crit is " << crit << endl;
            if (gsl_rng_uniform(rg) < crit)
            {
                //std::cout << " 008 g.Nd is " <<g.Nd<<endl;
                int nextidboundary0 = g.he[g.heidtoindex[heid_next_boundary]].nextid_boundary;
                int previdboundary0 = g.he[g.heidtoindex[heid0]].previd_boundary;
                //g.Nd-=g.he[heindex0].din;
                //g.Nd-=g.he[heopindex0].din;
                //g.Nd-=g.he[heindex_next_boundary].din;
                //g.Nd-=g.he[prevopindex0].din;
                //std::cout << "REMOVING DIMER four drugs removed " << g.he[heopindex0].din + g.he[heindex0].din +  g.he[heindex_next_boundary].din + g.he[prevopindex0].din<<endl;
                vector<int> vecupdate;
                if (g.v[g.vidtoindex[vi]].vneigh.size() > 0)
                {
                    for (vector<int>::iterator it = g.v[g.vidtoindex[vi]].vneigh.begin(); it != g.v[g.vidtoindex[vi]].vneigh.end(); ++it)
                    {
                        vecupdate.push_back(*it);
                    }
                }
                /*
                int still_in_vout = check_vid_in_vout(g, vi);
                if(still_in_vout>2){
                    std::cout << "WARNING: about to delete edges with a vertex that has other edges!!" << std::endl;
                    std::cout << still_in_vout << std::endl;
                    g.get_obs().dump_lammps_traj_dimers(g, 1000000);
                }
                */
                int success = g.delete_edge(heid0);
                if (success < 0)
                {
                    std::cout << "!!!heid_next_boundary-0" << endl;
                    std::exit(-1);
                }
//                std::cout << "updating index after removing dimer (l 2335)" << std::endl;
                g.update_index();
                success = g.delete_edge(heid_next_boundary); // next of op
                if (success < 0)
                {
                    std::cout << "!!!heid_next_boundary-2" << endl;
                    std::exit(-1);
                }
                /*
                still_in_vout = check_vid_in_vout(g, vi);
                if(still_in_vout>0){
                    std::cout << "WARNING: about to delete vertex that is still a vout!!" << std::endl;
                    std::cout << still_in_vout << std::endl;
                    g.get_obs().dump_lammps_traj_dimers(g, 1000001);
                }
                */
                //std::cout << "updating index after removing dimer (l 2343)" << std::endl;
                g.update_index();
                //std::cout << "checking verts before deleting vertex" << std::endl;
                //check_vout_in_vid(g);
		//241125 between here and next g.update_index() something is going wrong
		//FIXED: check whether the vertex is still associated with other half edges, if so don't delete it
		        if(check_vid_in_vout(g,vi)==0){
                    //std::cout << "deleting vertex " << vi << std::endl;
                    int x = g.delete_vertex(vi);
                    del_vert_counter++;
                    //std::cout << "Deleted "<< del_vert_counter << " times" << std::endl;
                    //std::cout << "Checking verts on l 2346" << std::endl;
                    //check_vout_in_vid(g);
                    if (x < 0)
                    {
                        std::cout << "error deleting vertex" << std::endl;
                        std::exit(-1);
                    }
                }
                else{
                    //Make sure vertex neighbors get updated after deleting intervening edges
                    //std::cout << "updating vertex neighbors after deleting edges" << std::endl;
                    no_del_vertex_counter++;

                    g.update_geometry_vertex(g.vidtoindex[vi]);
                    g.update_normals_vertex(g.vidtoindex[vi]);
                    g.update_excluder_top_vertex(g.vidtoindex[vi]);
                    g.update_neigh_vertex_and_neigh(vi);
                }
                g.set_prev_next(nextopid0, -1, -1); //prev of op
                //std::cout << "Checking verts on l 2352" << std::endl;
                //check_vout_in_vid(g);
                g.he[g.heidtoindex[nextopid0]].boundary_index = bi;
                //std::cout << "Checking verts on l 2356" << std::endl;
                //check_vout_in_vid(g);
                g.set_prev_next_boundary(previdboundary0, nextopid0);
                //std::cout << "Checking verts on l 2359" << std::endl;
                //check_vout_in_vid(g);
                g.set_prev_next_boundary(nextopid0, nextidboundary0);
                //std::cout << "Checking verts on l 2362" << std::endl;
                //check_vout_in_vid(g);
                //update new edges nex_boundary

                //g.update_half_edge(nextopid0);
                //g.update_half_edge(heid_prev_boundary);

                //multvec(g.v[g.vidtoindex(vi)].co,1,vco);

                //double de= g.compute_energy()-e1;
                //gbb=gb0next+gbnextprev+gb0prev;

                //delete[] vco;
                //std::cout << "updating index after deleting vertex in remove dimer (l 2366)" << std::endl;
                g.update_index(); //241125 getting segfault here
                for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                {
                    g.update_neigh_vertex(*it);
                }

                //ToDo
                //update new edges boundary index

                //std::cout << "00 remove dimer with previous accepted"<<endl;
                vecupdate.clear();
                return 2;
            }
            else
            { //removel not succesful
                //std::cout << "00 remove dimer with previous not accepted"<<endl;
                return 0;
            }
        }
        //delete[] vco;
    }

    return -1;
}

int MC::attempt_remove_monomer_dimer_drug(System &g, int heid0) /* 102220 THIS NEEDS UPDATE -> MOVE GEOMETRY TO geometry! */
{
    //std::cout << "in attempt_remove_monomer_dimer" << endl;
    //std::cout << "Nd is " <<g.Nd <<endl;

    if (!(g.is_boundary(heid0) > 0))
    {
        std::cout << "not on boundary cannot remove" << endl;
        std::exit(-1);
    }

    g.update_half_edge(heid0);
    int heindex0 = g.heidtoindex[heid0]; // index of this edge
    //int heid0type=g.he[heindex0].type;
    if ((g.he[heindex0].nextid != -1) || (g.he[heindex0].previd != -1))
    {
        if(debug_dimer_drug_removal==1) std::cout << " has next or previous cannot remove" << endl;
        return -1;
    }

    int bi = g.he[heindex0].boundary_index;
    if (bi == -1)
    {
        std::cout << "Error in boundary index in remove_monomer_dimer" << endl;
        std::exit(-1);
    }

    g.update_half_edge(g.he[heindex0].opid);

    int heopindex0 = g.heidtoindex[g.he[heindex0].opid]; // indexd of opposite edge
    int optype = g.he[heopindex0].type;
    int nextopid0 = g.he[heopindex0].nextid; // id of next of opposite edge
    int prevopid0 = g.he[heopindex0].previd;
    //std::cout << " nextopid0 " << nextopid0 << " prevopid0 " <<prevopid0 <<endl;
    if ((nextopid0 == -1) || (prevopid0 == -1))
    {
        // See the non-drug attempt_remove_monomer_dimer's identical check:
        // heid0's own opposite isn't part of a complete closed face, so
        // removal isn't well-defined via this edge -- reject rather than
        // kill the simulation (can genuinely happen on a heavily eroded
        // remnant for a randomly-picked boundary edge).
        if(debug_dimer_drug_removal==1) std::cout << "wrong geometry, no complete face on opposite side -- rejecting" << endl;
        return -1;
    }
    int nextopindex0 = g.heidtoindex[nextopid0]; // id of prev of opposite edge
    int prevopindex0 = g.heidtoindex[prevopid0];
    int opnexttype = g.he[nextopindex0].type;
    int opprevtype = g.he[prevopindex0].type;

   
    //There should never be drugs on boundary indices anyway, so this check is not strictly necessary
    if ((g.he[heindex0].din == 1))
    {
        if(debug_dimer_drug_removal==1) std::cout << "WARNING: Drug on a boundary half edge!!!. Skipping" << std::endl;
        //std::cout << " din=1 "<<endl;
        return (-1);
    }                                    // WITH DRUG NO REMOVAL
    int heid_prev_boundary = g.he[nextopindex0].opid; // now back to this side // ToDo this should be previd_boundary
    int heid_next_boundary = g.he[prevopindex0].opid; // after vertex // ToDo this should be nextid_boundary

    double gbb = 0;

    // Never remove monomer
    // first try remove monomer, if the edge is not a wedge, remove dimer
    if (g.is_boundary(heid_prev_boundary) < 0 && g.is_boundary(heid_next_boundary) < 0)
    {
     if ((g.is_vboundary(g.he[nextopindex0].vout) < 0 || g.Nboundary != 1) && \
       (g.v[g.vidtoindex[g.he[heindex0].vout]].doubleboundary==-1 && g.v[g.vidtoindex[g.he[heindex0].vin]].doubleboundary==-1 ) )// if Nboundary>0 allow for double boundary;
        {                                                                                                                               //delete monomer
        if(debug_dimer_drug_removal==1) std::cout << "Rejecting move, edge is a wedge" << std::endl;
        return -1;                                                                                                                               //delete monomer
        }
    }
    else // edge is not wedge so remove dimer //with previous or next
    {


        int heindex_prev_boundary = g.heidtoindex[heid_prev_boundary];
        int heindex_next_boundary = g.heidtoindex[heid_next_boundary];


        if(debug_dimer_drug_removal==1) std::cout << "check in dimer removal: " << g.is_boundary(heid_prev_boundary) << " " << g.he[heindex_prev_boundary].previd << " " << heid_prev_boundary << std::endl;
        //double *vco=new double[3];
        //remove dimer
        if (g.is_boundary(heid_prev_boundary) > 0 && g.he[heindex_prev_boundary].previd == -1 && g.v[g.vidtoindex[g.he[heindex0].vin]].doubleboundary==-1) //delete dimer this and next (inside)(nextopindex) / this and prev (on boundary)  there should be nno bonds between this and previous
        {

            if(debug_dimer_drug_removal==1) std::cout << "In dimer removal" << std::endl;
            
            //std::cout << "00 remove dimer with next (previd_boundary) "<<endl;  //remove this and previd_boundary=heid_prev_boundary
            
            //Reject attempt if there are drugs bound to other interfaces
            //Check if previous of opposite edge has drug
            prevopindex0 = g.heidtoindex[prevopid0];
            if(g.he[prevopindex0].din==1){
                if(debug_dimer_drug_removal==1) std::cout << "Rejecting dimer-of-dimer removal because of drug at other interface." << std::endl;
                return -1;
            }
            //Check if opposite edge has drug
            int opprevboundindex0 = g.heidtoindex[g.he[heindex_prev_boundary].opid];
            if(g.he[heopindex0].din==1){
                if(debug_dimer_drug_removal==1) std::cout << "Rejecting dimer-of-dimer removal because of drug at other interface." << std::endl;
                return -1;
            }

            //LBF: correcting this 2/16/26
            //Should be opposite of next boundary edge
            //if (g.he[heopindex0].din == 1) //Checking that this interface has drug bound
            int opnextboundindex0 = g.heidtoindex[g.he[heindex_next_boundary].opid];
            //if (g.he[g.heidtoindex[nextopid0]].din == 1 ) //Checks that drug is bound at interface
            if (g.he[nextopindex0].din==1) //Checks that drug is bound at interface
            {
            if (g.he[heindex0].type == 0 || g.he[heindex0].type==3)
            {
            if(g.he[heindex_prev_boundary].type==0 || g.he[heindex_prev_boundary].type==3)
            {
            

            // int yid=g.he[heindex0].nextid;
            int vi = g.he[heopindex0].vout;

            //Reject moves that attempt to remove dimers with more than one vertex
            int still_in_vout = check_vid_in_vout(g, vi);
            if(still_in_vout>2){
                std::cout << "Rejecting attempt to remove dimer where vertex is shared by others" << std::endl;
                return (-1);
            }
            if (creates_dangling_dimer(g, {heid0, g.he[heindex0].opid, heid_prev_boundary, g.he[g.heidtoindex[heid_prev_boundary]].opid}, std::set<int>(), -1))
                return (-1); // never leave a vertex with a single dimer

            //gbb+= g.find_gbb(optype,opnexttype,opprevtype); //whole triangle
            gbb += g.find_dg(optype, opnexttype, g.he[g.heidtoindex[nextopid0]].din);
            gbb += g.find_dg(opnexttype, opprevtype, g.he[prevopindex0].din);
            gbb += g.find_dg(opprevtype, optype, g.he[heopindex0].din);
            double de = -(g.stretch_energy(heindex0) + g.stretch_energy(g.heidtoindex[heid_prev_boundary]));
            de -= g.bend_energy(g.heidtoindex[heid_next_boundary]);

            de -= (g.dimer_bend_energy(heopindex0));
            de -= (g.dimer_bend_energy(nextopindex0) + g.dimer_bend_energy(prevopindex0));
            //if (yid!=-1) {  de-=g.dimer_bend_energy(heindex0);}

            //if (xid!=-1 && g.he[xindex].nextid==heid_prev_boundary) {
            //    gbb+=g.find_dg( g.he[xindex].type,g.he[g.heidtoindex[heid_prev_boundary]].type);
            //     de-=g.dimer_bend_energy(xindex);
            //xidconnect=1;
            //}

            
            /* test !!!!
                if (abs(de-(g.compute_energy()-e11)>0.0000000001)) 
                {//std::cout << "in remove dimer 111 des don't match" << de-(g.compute_energy()-e11) << endl; 
                std::cout << "e11 "<< e11 <<endl; std::cout << "de "<< de <<endl; std::cout << "g.compute_energy() "<< g.compute_energy() <<endl;  
                std::cout << "g.compute_energy() -e11 "<< g.compute_energy()-e11 <<endl; std::exit(-1);} */

            de -= (gbb - (g.mu[g.he[heindex0].type] + g.mu[g.he[heindex_prev_boundary].type]));
            de -= conf_free_energy(g, {heid0, heid_prev_boundary});
            //
            //**************************
            // gaussian correction
            //**************************
            double *tempv1 = new double[3];
            //double *dis_vector=new double[3];
            int heidtemp=g.he[nextopindex0].nextid;
            int dov = g.new_vertex_edge(g.heidtoindex[heidtemp], tempv1,g.he[heopindex0].type); // heopindex0 = g.heidtoindex[g.he[g.heidtoindex[heidtemp]].nextid]
            if(dov==-1)
            {
                delete[] tempv1;
                return -1;
            }
            //std::cout<<"tmpv1 "<< tempv1[0] <<" "<<tempv1[1] <<" "<<tempv1[2] <<" "<<endl;
            double dis_new=veclen(tempv1,g.v[g.vidtoindex[vi]].co);
            //std::cout<<dis_new << " " << isnan(dis_new)<<endl;
            //if (isnan(dis_new)) std::exit(-1);
            //subvec(tempv1,g.v[g.vidtoindex[vi]].co,dis_vector);
            //double dis_new=g.find_project_dist_axes(g.heidtoindex[heidtemp], tempv1, g.v[g.vidtoindex[vi]].co , dis_vector );
            //############# dist remove
            /*ofstream myfile;
            myfile.open ("removedist.txt", ios::out | ios::app);
            myfile <<dis_new<<endl;
            myfile.close();*/
            //std::cout<<x<<endl;
            delete[] tempv1;
            //double vp = 1/(gsl_ran_gaussian_pdf(dis_new, g.gaussian_sigma));
            double vp = pow((sqrt(2*M_PI)*g.gaussian_sigma),3)/( exp(-((dis_new*dis_new)/(2*g.gaussian_sigma*g.gaussian_sigma))) );
            double crit = exp(-de / g.T) / (2 * vp); 
            if(debug_dimer_drug_removal==1) {
                crit = 1;
                std::cout << " crit is " << crit << endl;
            }
            if (gsl_rng_uniform(rg) < crit) //delete dimer this and next (inside)(nextopindex) / this and prev (on boundary)
            {
                int nextidboundary0 = g.he[g.heidtoindex[heid0]].nextid_boundary;
                int previdboundary0 = g.he[g.heidtoindex[heid_prev_boundary]].previd_boundary;

                vector<int> vecupdate;
                if (g.v[g.vidtoindex[vi]].vneigh.size() > 0)
                {
                    for (vector<int>::iterator it = g.v[g.vidtoindex[vi]].vneigh.begin(); it != g.v[g.vidtoindex[vi]].vneigh.end(); ++it)
                    {
                        vecupdate.push_back(*it);
                    }
                }
                //std::cout << " 006 g.Nd is " <<g.Nd<<endl;

                //WITHDRUG No removal
                g.Nd-=g.he[heindex0].din;
                g.Nd-=g.he[heopindex0].din;
                g.Nd-=g.he[heindex_prev_boundary].din;
                g.Nd-=g.he[nextopindex0].din;

                //LBF: check this again
                if(debug_dimer_drug_removal==1) std::cout << "REMOVING DIMER four drugs removed " << g.he[heopindex0].din + g.he[heindex0].din +  g.he[heindex_prev_boundary].din + g.he[nextopindex0].din<<endl;
                //std::cout << "removing heid0 and heid_prev_boundary " << heid0 <<" " << heid_prev_boundary <<endl;
                int success = g.delete_edge(heid0);
                if (success < 0)
                {
                    std::cout << "!!!" << endl;
                    std::exit(-1);
                }
//                std::cout << "updating index after removing dimer w drug (l 2650)" << std::endl;
                g.update_index();
                success = g.delete_edge(heid_prev_boundary); // next of op
                if (success < 0)
                {
                    std::cout << "!!!" << endl;
                    std::exit(-1);
                }
//                std::cout << "updating index after removing dimer w drug (l 2658)" << std::endl;
                g.update_index();
                int x = g.delete_vertex(vi);
                if (x < 0)
                {
                    std::cout << "error deleting vertex" << std::endl;
                    std::exit(-1);
                }

                g.set_prev_next(prevopid0, -1, -1); //prev of op
                g.he[g.heidtoindex[prevopid0]].boundary_index = bi;
                g.set_prev_next_boundary(prevopid0, nextidboundary0);
                g.set_prev_next_boundary(previdboundary0, prevopid0);
                //update new edges nex_boundary

//                std::cout << "updating index after removing vertex in dimer w drug (l 2672)" << std::endl;
                g.update_index();
                for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                {
                    g.update_neigh_vertex(*it);
                }

                //ToDo
                //update new edges boundary index

                //std::cout << "00 remove dimer with next accepted "<<endl;
                vecupdate.clear();
                return 2;
            }
            // no need for anything if removal cannot happen
            else
            {
                //std::cout << "00 remove dimer with previous not accepted "<<endl;
                return 0;
            }
        }
        }
        }
        }
        else if (g.is_boundary(heid_next_boundary) > 0 && g.he[heindex_next_boundary].nextid == -1) //delete dimer this and previous (inside)(prevopindex) / this and next (on boundary) there should be no bonds between next_boudary and its next
        {                                                                 //delete dimer this and prev

            //std::cout << "00 remove dimer with previous (heid_next_boundary) "<<endl; //with opid_boundary=heid_next_boundary
            //if (g.he[g.heidtoindex[heid_next_boundary]].din==1) return -1;
            //if (g.he[heindex_next_boundary].din==1 || g.he[g.heidtoindex[prevopid0]].din==1 ) { return(-1);} //WITHDRUG no removal
            
            //Reject attempt if there are drugs bound to other interfaces
            //Check if next of opposite edge has drug bound 
            if(g.he[nextopindex0].din==1){
                if(debug_dimer_drug_removal==1) std::cout << "Rejecting dimer-of-dimer removal because of drug at other interface." << std::endl;
                return -1;
            }
            //Check if prev of opposite edge has drug bound
            if(g.he[prevopindex0].din==1){
                if(debug_dimer_drug_removal==1) std::cout << "Rejecting dimer-of-dimer removal because of drug at other interface." << std::endl;
                return -1;
            }

            //LBF: correcting this 2/16/26
            //Should be opposite of next boundary edge
            //if (g.he[heopindex0].din == 1) //Checking that this interface has drug bound
            int opnextboundindex0 = g.heidtoindex[g.he[heindex_next_boundary].opid];
            if (g.he[heopindex0].din==1)
            {
            if (g.he[heindex0].type == 0 || g.he[heindex0].type==3)
            {
            if(g.he[heindex_next_boundary].type==0 || g.he[heindex_next_boundary].type==3)
            {
            
            int vi = g.he[heopindex0].vin;

            //Reject moves that attempt to remove dimers with more than one vertex
            int still_in_vout = check_vid_in_vout(g, vi);
            if(still_in_vout>2){
                std::cout << "Rejecting attempt to remove dimer where vertex is shared by others" << std::endl;
                return (-1);
            }
            if (creates_dangling_dimer(g, {heid0, g.he[heindex0].opid, heid_next_boundary, g.he[g.heidtoindex[heid_next_boundary]].opid}, std::set<int>(), -1))
                return (-1); // never leave a vertex with a single dimer

            //gbb+= g.find_gbb(optype,opnexttype,opprevtype); //whole triangle
            gbb += g.find_dg(optype, opnexttype, g.he[g.heidtoindex[nextopid0]].din);
            gbb += g.find_dg(opnexttype, opprevtype, g.he[g.heidtoindex[prevopid0]].din);
            gbb += g.find_dg(opprevtype, optype, g.he[heopindex0].din);
            double de = -(g.stretch_energy(heindex0) + g.stretch_energy(g.heidtoindex[heid_next_boundary]));
            de -= g.bend_energy(g.heidtoindex[heid_prev_boundary]);

            de -= (g.dimer_bend_energy(heopindex0));
            de -= (g.dimer_bend_energy(g.heidtoindex[nextopid0]) + g.dimer_bend_energy(g.heidtoindex[prevopid0]));

            de -= (gbb - (g.mu[g.he[heindex0].type] + g.mu[g.he[heindex_next_boundary].type]));
            de -= conf_free_energy(g, {heid0, heid_next_boundary});

            //**************************
            // gaussian correction
            //**************************
            double *tempv1 = new double[3];
            //double *dis_vector=new double[3];
            int heidtemp=g.he[heopindex0].nextid;
            int dov = g.new_vertex_edge(g.heidtoindex[heidtemp], tempv1,g.he[prevopindex0].type); // prevopindex = ? g.heidtoindex[g.he[g.heidtoindex[heidtemp]].nextid]
            if(dov==-1)
            {
                delete[] tempv1;
                return -1;
            }
            double dis_new=veclen(tempv1,g.v[g.vidtoindex[vi]].co);
            //std::cout<<"tmpv1 "<< tempv1[0] <<" "<<tempv1[1] <<" "<<tempv1[2] <<" "<<endl;
            //std::cout<<dis_new << " " << isnan(dis_new)<<endl;
            if (isnan(dis_new)){
                std::cout << "error: nan" << std::endl;
                std::exit(-1);
            }
            //subvec(tempv1,g.v[g.vidtoindex[vi]].co,dis_vector);
            // dis_new=g.find_project_dist_axes(g.heidtoindex[heidtemp], tempv1, g.v[g.vidtoindex[vi]].co , dis_vector );
            //############# dist remove
            /*ofstream myfile;
            myfile.open ("removedist.txt", ios::out | ios::app);
            myfile <<dis_new<<endl;
            myfile.close();*/
            //std::cout<<x<<endl;
            delete[] tempv1;

            //double vp = 1/(gsl_ran_gaussian_pdf(dis_new, g.gaussian_sigma));

            double vp = pow((sqrt(2*M_PI)*g.gaussian_sigma),3)/( exp(-((dis_new*dis_new)/(2*g.gaussian_sigma*g.gaussian_sigma))) );

            double crit = exp(-de / g.T) / (2 * vp);
            //delete[] dis_vector;
            if(debug_dimer_drug_removal==1) {
                crit = 1;
                std::cout << " crit is " << crit << endl;
            }            
            if (gsl_rng_uniform(rg) < crit)
            {
                //std::cout << " 008 g.Nd is " <<g.Nd<<endl;
                int nextidboundary0 = g.he[g.heidtoindex[heid_next_boundary]].nextid_boundary;
                int previdboundary0 = g.he[g.heidtoindex[heid0]].previd_boundary;
                g.Nd-=g.he[heindex0].din;
                g.Nd-=g.he[heopindex0].din;
                g.Nd-=g.he[heindex_next_boundary].din;
                g.Nd-=g.he[prevopindex0].din;
                if(debug_dimer_drug_removal==1) std::cout << "REMOVING DIMER four drugs removed " << g.he[heopindex0].din + g.he[heindex0].din +  g.he[heindex_next_boundary].din + g.he[prevopindex0].din<<endl;
                vector<int> vecupdate;
                if (g.v[g.vidtoindex[vi]].vneigh.size() > 0)
                {
                    for (vector<int>::iterator it = g.v[g.vidtoindex[vi]].vneigh.begin(); it != g.v[g.vidtoindex[vi]].vneigh.end(); ++it)
                    {
                        vecupdate.push_back(*it);
                    }
                }
                int success = g.delete_edge(heid0);
                if (success < 0)
                {
                    std::cout << "!!!heid_next_boundary-0" << endl;
                    std::exit(-1);
                }
//                std::cout << "updating index after removing dimer (l 2776)" << std::endl;
                g.update_index();
                success = g.delete_edge(heid_next_boundary); // next of op
                if (success < 0)
                {
                    std::cout << "!!!heid_next_boundary-2" << endl;
                    std::exit(-1);
                }
//                std::cout << "updating index after removing dimer (l 2784)" << std::endl;
                g.update_index();
                int x = g.delete_vertex(vi);
                if (x < 0)
                {
                    std::cout << "error deleting vertex" << std::endl;
                    std::exit(-1);
                }
                g.set_prev_next(nextopid0, -1, -1); //prev of op
                g.he[g.heidtoindex[nextopid0]].boundary_index = bi;
                g.set_prev_next_boundary(previdboundary0, nextopid0);
                g.set_prev_next_boundary(nextopid0, nextidboundary0);
                //update new edges nex_boundary

                //g.update_half_edge(nextopid0);
                //g.update_half_edge(heid_prev_boundary);

                //multvec(g.v[g.vidtoindex(vi)].co,1,vco);

                //double de= g.compute_energy()-e1;
                //gbb=gb0next+gbnextprev+gb0prev;

                //delete[] vco;
//                std::cout << "updating index after removing vertex in dimer (l 2806)" << std::endl;
                g.update_index();
                for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                {
                    g.update_neigh_vertex(*it);
                }

                //ToDo
                //update new edges boundary index

                //std::cout << "00 remove dimer with previous accepted"<<endl;
                vecupdate.clear();
                return 2;
            }
            else
            { //removel not succesful
                if(debug_dimer_drug_removal==1) std::cout << "00 remove dimer with previous not accepted"<<endl;
                return 0;
            }
        }
        }
        }
        }
        //delete[] vco;
    }

    if(debug_dimer_drug_removal==1) std::cout << "No other errors, just rejecting" << std::endl;
    return -1;
}

int MC::attempt_wedge_fusion(System &g)
{
    //ToDo : update it to read pairs from a vector of pairs
    //std::cout << "in attempt wedge Fusion  " << endl;
    
//    std::cout << "updating index in attempt wedge fusion (l 2839)" << std::endl;
    g.update_index();

    g.update_fusion_pairs_he();

    /*for (vector<int>::iterator it = g.boundary.begin(); it != g.boundary.end(); ++it)
        {
            int heindex00=g.heidtoindex[*it];
            std::cout<< " he is " << *it << " he_prev_wedge_fusion_heid " << g.he[heindex00].prev_wedge_fusion_heid << endl;
            std::cout<< " he is " << *it << " he_next_wedge_fusion_heid " << g.he[heindex00].next_wedge_fusion_heid << endl;
            std::cout<< " he is " << *it << " he_prev_fusion_heid " << g.he[heindex00].prev_fusion_heid << endl;
            std::cout<< " he is " << *it << " he_next_fusion_heid " << g.he[heindex00].next_fusion_heid << endl;
        }*/

    if (g.fusionwedgehe.size() == 0)
    {
        return -1;
    }
    /*for (vector<int>::iterator it = g.fusionwedgehe.begin(); it != g.fusionwedgehe.end(); ++it)
        {
            int heindex00=g.heidtoindex[*it];
            if (g.he[heindex00].prev_wedge_fusion_heid!=-1) std::cout<< " he is " << *it << " he_prev_wedge_fusion_heid " << g.he[heindex00].prev_wedge_fusion_heid << endl;
            if (g.he[heindex00].next_wedge_fusion_heid!=-1) std::cout<< " he is " << *it << " he_next_wedge_fusion_heid " << g.he[heindex00].next_wedge_fusion_heid << endl;
            if (g.he[heindex00].prev_fusion_heid!=-1) std::cout<< " he is " << *it << " he_prev_fusion_heid " << g.he[heindex00].prev_fusion_heid << endl;
            if (g.he[heindex00].next_fusion_heid!=-1) std::cout<< " he is " << *it << " he_next_fusion_heid " << g.he[heindex00].next_fusion_heid << endl;
            //dump_restart_lammps_data_file(g,11111111);
            //std::cout << "exit for now"<<endl;
            //std::exit(-1);
        }
    for (vector<int>::iterator it = g.fusionwedgehe.begin(); it != g.fusionwedgehe.end(); ++it)
        {
            int heindex00=g.heidtoindex[*it];
            if (g.he[heindex00].prev_wedge_fusion_heid!=-1) std::cout<< " In fusion he is " << *it << " he_prev_wedge_fusion_heid " << g.he[heindex00].prev_wedge_fusion_heid << endl;
            if (g.he[heindex00].next_wedge_fusion_heid!=-1) std::cout<< " In fusion he is " << *it << " he_next_wedge_fusion_heid " << g.he[heindex00].next_wedge_fusion_heid << endl;
            if (g.he[heindex00].prev_fusion_heid!=-1) std::cout<< " In fusion he is " << *it << " he_prev_fusion_heid " << g.he[heindex00].prev_fusion_heid << endl;
            if (g.he[heindex00].next_fusion_heid!=-1) std::cout<< " In fusion he is " << *it << " he_next_fusion_heid " << g.he[heindex00].next_fusion_heid << endl;
            //dump_restart_lammps_data_file(g,11111111);
            //std::cout << "exit for now"<<endl;
            //std::exit(-1);
        }*/

    int ind = gsl_rng_uniform_int(rg, g.fusionwedgehe.size());

    int heid0 = g.fusionwedgehe[ind];
    //std::cout << "00 heid for fusion is " << heid0 <<endl;
    int heindex0 = g.heidtoindex[heid0];
    int heindex_next = -1;
    int heindex_prev = -1;
    int vidi = -1;
    int vidj = -1;
    if ((g.he[heindex0].prev_wedge_fusion_heid == -1) && (g.he[heindex0].next_wedge_fusion_heid == -1))
    {
        std::cout << "why wrong choice in wege fusion" << endl;
        std::exit(-1);
        return -1;
    }
    else if ((g.he[heindex0].prev_wedge_fusion_heid != -1) && (g.he[heindex0].next_wedge_fusion_heid != -1))
    { // if has both choose randomly
        if (gsl_rng_uniform(rg) < .5)
        { // with prev
            heindex_next = heindex0;
            heindex_prev = g.heidtoindex[g.he[heindex_next].prev_wedge_fusion_heid];
            vidi = g.he[heindex_next].vin;
            vidj = g.he[heindex_prev].vout;
        }
        else
        { // with next
            heindex_prev = heindex0;
            heindex_next = g.heidtoindex[g.he[heindex_prev].next_wedge_fusion_heid];
            vidi = g.he[heindex_next].vin;
            vidj = g.he[heindex_prev].vout;
        }
    }
    else if (g.he[heindex0].prev_wedge_fusion_heid != -1)
    {
        heindex_next = heindex0;
        heindex_prev = g.heidtoindex[g.he[heindex_next].prev_wedge_fusion_heid];
        vidi = g.he[heindex_next].vin;
        vidj = g.he[heindex_prev].vout;
    }
    else if (g.he[heindex0].next_wedge_fusion_heid != -1)
    {
        heindex_prev = heindex0;
        heindex_next = g.heidtoindex[g.he[heindex_prev].next_wedge_fusion_heid];
        vidi = g.he[heindex_next].vin;
        vidj = g.he[heindex_prev].vout;
    }
    // A dangling dimer's free end (a vertex with a single dimer) has that
    // dimer's own two halfedges on either side of its boundary gap, which the
    // boundary relinking below does not handle (it left broken links that
    // made update_boundary exit). Such ends are removed by
    // attempt_remove_merge_dimer instead.
    if (vertex_degree(g, vidi) < 2 || vertex_degree(g, vidj) < 2)
        return -1;
    int heid_next = g.he[heindex_next].id;
    int heid_prev = g.he[heindex_prev].id;

    int nextidboundary0 = g.he[heindex_prev].nextid_boundary;
    int previdboundary0 = g.he[heindex_next].previd_boundary;

    //std::cout << "wedge fusion pair chosen" <<endl;

    int heidm = g.he[heindex_next].nextid;
    int bondnextm = 1;
    int bondmprev = -1;
    if (heidm == -1)
    {
        heidm = g.he[heindex_prev].previd;
        bondnextm = -1;
        bondmprev = 1;
    }
    if (heidm == -1)
    {
        std::cout << "WRONG Geometry in wedge fusion" << endl;
        std::exit(-1);
    }

    // heidm is assumed to be the third edge that closes the
    // (heid_prev, heid_next, heidm) triangle once vidi/vidj are merged, but
    // get_next_fusion_heid only verifies that vidi and vidj are *connected*
    // by some path in the mesh graph, not that this specific mesh-adjacent
    // edge actually closes the triangle. One of the two vin/vout relations
    // is guaranteed by direct mesh adjacency depending on which branch above
    // picked heidm; check the other one explicitly and reject rather than
    // corrupt the mesh / crash in set_prev_next below.
    bool heidm_closes_triangle = (bondnextm > 0)
        ? (g.he[g.heidtoindex[heidm]].vout == g.he[heindex_prev].vin)
        : (g.he[g.heidtoindex[heidm]].vin == g.he[heindex_next].vout);
    if (!heidm_closes_triangle)
    {
        return -1;
    }

    // Snapshot heid_prev/heid_next/heidm's boundary-chain bookkeeping
    // (boundary_index, previd_boundary, nextid_boundary) before any
    // mutation below touches them. Nothing between here and the
    // accept/reject decision ever writes these 3 fields for any of the 3
    // edges (only their front-face nextid/previd, via set_prev_next, and
    // vidi/vidj's own edges' vin/vout), so these snapshots are exactly
    // their pre-attempt values.
    //
    // The previous reject-path logic tried to *reconstruct* these fields
    // from scratch (assigning bi to each edge's boundary_index and
    // re-splicing previdboundary0->heid_next->heidm->heid_prev->nextidboundary0
    // via set_prev_next_boundary), which assumed heidm is a genuine
    // boundary-loop member on the side that gets reset -- but heidm is
    // only ever found via a pre-existing *front* link to heid_next or
    // heid_prev (see bondnextm/bondmprev above), so its real
    // previd_boundary/nextid_boundary/boundary_index depend on facts this
    // function doesn't have enough information to re-derive in general.
    // Restoring the exact snapshot instead of re-deriving it sidesteps
    // that entirely and is correct regardless (confirmed via
    // test_mod_salt_disassemble.in, which reproducibly hit "error in
    // boundary index" from this exact path before this fix).
    int heidprevindex_snap = g.heidtoindex[heid_prev];
    int heidnextindex_snap = g.heidtoindex[heid_next];
    int heidmindex_snap = g.heidtoindex[heidm];
    int snap_bi[3] = {g.he[heidprevindex_snap].boundary_index, g.he[heidnextindex_snap].boundary_index, g.he[heidmindex_snap].boundary_index};
    int snap_prevb[3] = {g.he[heidprevindex_snap].previd_boundary, g.he[heidnextindex_snap].previd_boundary, g.he[heidmindex_snap].previd_boundary};
    int snap_nextb[3] = {g.he[heidprevindex_snap].nextid_boundary, g.he[heidnextindex_snap].nextid_boundary, g.he[heidmindex_snap].nextid_boundary};

    // now save th status
    //std::cout << "heid_prev " << heid_prev << " heid_next " << heid_next<< "heidm" << heidm <<endl;

    double e1 = 0;

    //e1 += g.vertex_energy(vidi);
    //e1 += g.vertex_energy(vidj);
    e1 = g.compute_energy();

    //save vecupdate old neighbors except vidi , vidj
    int vindexi = g.vidtoindex[vidi];
    int vindexj = g.vidtoindex[vidj];

    vector<int> vecupdate;
    for (vector<int>::iterator it = g.v[vindexj].vneigh.begin(); it != g.v[vindexj].vneigh.end(); ++it)
    {
        if (*it != vidi)
            vecupdate.push_back(*it);
    }

    for (vector<int>::iterator it = g.v[vindexi].vneigh.begin(); it != g.v[vindexi].vneigh.end(); ++it)
    {
        if (*it != vidj)
            vecupdate.push_back(*it);
    }

    //save old vertex i
    VTX *vtxi;
    vtxi = new VTX;
    g.save_vtx(vidi, vtxi);

    //save old vertex j
    VTX *vtxj;
    vtxj = new VTX;
    g.save_vtx(vidj, vtxj);

    double *tempv = new double[3];
    double *newv = new double[3];
    centvec(g.v[vindexi].co, g.v[vindexj].co, newv); //tempv if random
    //no random position
    //g.move_p(tempv, newv, r);

    //add_new vertex  vid is newvid
    g.add_vertex(newv);
    int newvid = g.Nvlast - 1;
    //update index
//    std::cout << "updating index after adding vertex in wedge fusion (l 2996)" << std::endl;
    g.update_index(); // work ids after this
    //std::cout << " newvid is " << newvid << " vidtoindex[newvid] is " << g.vidtoindex[newvid] << " Nv is " << g.Nv << endl;
    delete[] tempv;
    delete[] newv;

    //std::cout << "new vertex added" << endl;

    //merging vertices
    //std::cout<< " After addition g.Nv " << g.Nv <<endl;
    int newvindex = g.vidtoindex[newvid];
    vindexi = g.vidtoindex[vidi];
    vindexj = g.vidtoindex[vidj];
    for (vector<int>::iterator ithe = g.v[vindexi].hein.begin(); ithe != g.v[vindexi].hein.end(); ++ithe)
    {

        g.v[newvindex].hein.push_back(*ithe);
        int heindex0 = g.heidtoindex[*ithe];
        g.he[heindex0].vout = newvid;
        g.he[g.heidtoindex[g.he[heindex0].opid]].vin = newvid;
        g.update_half_edge(g.he[heindex0].id);
        g.update_half_edge(g.he[heindex0].opid);
    }

    for (vector<int>::iterator ithe = g.v[vindexj].hein.begin(); ithe != g.v[vindexj].hein.end(); ++ithe)
    {

        g.v[newvindex].hein.push_back(*ithe);
        int heindex0 = g.heidtoindex[*ithe];
        g.he[heindex0].vout = newvid;
        g.he[g.heidtoindex[g.he[heindex0].opid]].vin = newvid;
        g.update_half_edge(g.he[heindex0].id);
        g.update_half_edge(g.he[heindex0].opid);
    }

    if (vindexi > vindexj)
    {
        g.delete_vertex(vidi);
        g.delete_vertex(vidj);
    }
    else
    {
        g.delete_vertex(vidj);
        g.delete_vertex(vidi);
    }

    //std::cout<< " After delete g.Nv " << g.Nv <<endl;
//    std::cout << "updating index after deleting vertex in wedge fusion (l 3043)" << std::endl;
    g.update_index();

    //can do only for those not connected
    //g.he[g.heidtoindex[heid_next]].previd=heid_prev;
    //g.he[g.heidtoindex[heid_prev]].nextid=heid_next;
    //g.set_prev_next(hei_, heidprev, heidnext);
    //g.set_prev_next(heidprev, heidnext, heidm);
    //g.set_prev_next(heidnext, heidm, heidprev);
    //std::cout << "in wedge fusion set next prev " << endl;
    //std::cout << " heid_next, heid_prev, heidm "<< heid_next<< " "<< heid_prev << " " << heidm << endl;
    g.set_prev_next(heid_next, heid_prev, heidm);
    //std::cout<<"heid_next next_prev set"<<endl;
    g.set_prev_next(heidm, heid_next, heid_prev);
    //std::cout<<"heidm next_prev set"<<endl;
    g.set_prev_next(heid_prev, heidm, heid_next);
    //std::cout<<"heid_prev next_prev set"<<endl;

    //std::cout << "in wedge fusion next prev is set " << endl;

    //g.update_normals();
    // //std::cout << "in fusion normald updated " << endl;
    //final configuration  // binding energies!
    double e2 = g.find_dg(g.he[g.heidtoindex[heid_prev]].type, g.he[g.heidtoindex[heid_next]].type, g.he[heindex_next].din);

    if (bondnextm < 0)
    {
        e2 += g.find_dg(g.he[g.heidtoindex[heid_next]].type, g.he[g.heidtoindex[heidm]].type, g.he[g.heidtoindex[heidm]].din);
    }
    if (bondmprev < 0)
    {
        e2 += g.find_dg(g.he[g.heidtoindex[heidm]].type, g.he[g.heidtoindex[heid_prev]].type, g.he[g.heidtoindex[heid_prev]].din);
    }
    //std::cout << " now new structure " << endl;
    g.update_normals();
    g.update_excluder_top_vertex(g.vidtoindex[newvid]);

    //std::cout << " now new structure " << endl;
    //int overlap = -1;

    e2 += g.compute_energy(); //g.vertex_energy(newvid);

    // //std::cout << "in fusion normald updated " << endl;
    //final configuration  // binding energies!

    //double vp = 1; //4 / 3. * 4 * M_PI * g.xi * g.xi * g.xi;
    double vp = g.l_thermal_kappa * g.l_thermal_kappa * g.l_thermal_kappa;
    double de = e2 - e1;
    //std::cout <<"de is " <<de <<endl;
    double crit = exp(-de / g.T) * 2 / (vp); //double check
    if (g.Test_assembly == 1)
    {
        crit = 1;
    }
    //std::cout << "crit is "<<crit <<endl;
    //std::cout << " for now neglecting overlap " <<endl;
    int overlapflag = -1;
    //
    /* update neighbors of "neighbors of vtxi and vtxj"  */
    for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
    {
        g.update_neigh_vertex(*it);
    }

    g.update_neigh_vertex(newvid);
    int newvindex0 = g.vidtoindex[newvid];
    if (g.v[newvindex0].vneigh.size() > 0)
    {
        for (vector<int>::iterator it = g.v[newvindex0].vneigh.begin(); it != g.v[newvindex0].vneigh.end(); ++it)
        {
            g.update_neigh_vertex(*it);
            //vecupdate.push_back(*it);
        }
    }

    if (g.check_overlap_g(newvid) < 0)
    {
        overlapflag = 1;
    }
    else
    {
        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
        {

            if (g.check_overlap_g(*it) < 0)
            {
                overlapflag = 1;
            }
        }
    }
    if (gsl_rng_uniform(rg) < crit && overlapflag == -1)
    {
        std::cout << "wedge fusion  crit is met" << endl;

        //g.check_odd_neigh();
        // update boundary nextid
        g.set_prev_next_boundary(previdboundary0, nextidboundary0);
        vecupdate.clear();
        delete vtxi;
        delete vtxj;
        return 1;
    }
    else
    {
        //std::cout << "fusion not accepted  now move things back to what it was " << endl; //
        //std::exit(-1);
        g.he[g.heidtoindex[heid_prev]].nextid = -1;
        g.he[g.heidtoindex[heid_next]].previd = -1;

        if (bondnextm < 0)
        {

            g.he[g.heidtoindex[heid_next]].nextid = -1;
            g.he[g.heidtoindex[heidm]].previd = -1;
        }
        if (bondmprev < 0)
        {
            g.he[g.heidtoindex[heid_prev]].previd = -1;
            g.he[g.heidtoindex[heidm]].nextid = -1;
        }
        //std::cout<<"attempt_vertex_fusion not accepted" <<endl;
        // Restore heid_prev/heid_next/heidm's boundary-chain bookkeeping
        // (and whatever they're linked to, e.g. previdboundary0/
        // nextidboundary0) to their exact pre-attempt values -- see the
        // snapshot taken above for why this replaces the previous
        // re-derivation-based restore.
        g.he[g.heidtoindex[heid_prev]].boundary_index = snap_bi[0];
        g.he[g.heidtoindex[heid_prev]].previd_boundary = snap_prevb[0];
        g.he[g.heidtoindex[heid_prev]].nextid_boundary = snap_nextb[0];

        g.he[g.heidtoindex[heid_next]].boundary_index = snap_bi[1];
        g.he[g.heidtoindex[heid_next]].previd_boundary = snap_prevb[1];
        g.he[g.heidtoindex[heid_next]].nextid_boundary = snap_nextb[1];

        g.he[g.heidtoindex[heidm]].boundary_index = snap_bi[2];
        g.he[g.heidtoindex[heidm]].previd_boundary = snap_prevb[2];
        g.he[g.heidtoindex[heidm]].nextid_boundary = snap_nextb[2];

        //std::cout << "fusion not accepted deleting  newvid "<< newvid << endl;
        //vector<int> vecupdate;
        int vindextemp = g.vidtoindex[newvid];
        //std::cout << "newvid  vindex is "<< vindextemp << endl;
        //std::cout << " now delete its neighbors " << endl;
        if (g.v[vindextemp].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindextemp].vneigh.begin(); it != g.v[vindextemp].vneigh.end(); ++it)
            {
                vecupdate.push_back(*it);
            }
        }

        //std::cout << "g.Nv " << g.Nv <<endl;
        //std::cout << "fusion not accepted adding vtxi back" << endl;
        g.add_vertex(vtxi->co);

        int lastindex = g.vidtoindex[g.Nvlast - 1];
        for (vector<int>::iterator ithe = vtxi->hein.begin(); ithe != vtxi->hein.end(); ++ithe)
        {

            int heindex = g.heidtoindex[*ithe];
            g.v[lastindex].hein.push_back(*ithe);
            g.he[heindex].vout = g.v[lastindex].vid;
            g.he[g.heidtoindex[g.he[heindex].opid]].vin = g.v[lastindex].vid;
            g.update_half_edge(g.he[heindex].id);
            g.update_half_edge(g.he[heindex].opid);
        }
        //std::cout << "g.Nv " << g.Nv <<endl;
        //std::cout << "fusion not accepted adding vtxj back" << endl;
        g.add_vertex(vtxj->co);

        lastindex = g.vidtoindex[g.Nvlast - 1];
        for (vector<int>::iterator ithe = vtxj->hein.begin(); ithe != vtxj->hein.end(); ++ithe)
        {
            int heindex = g.heidtoindex[*ithe];
            g.v[lastindex].hein.push_back(*ithe);
            ////std::cout << "updating vout of he " << g.he[heindex].id << "index " << heindex << " *ithe " << *ithe <<endl;
            g.he[heindex].vout = g.v[lastindex].vid;
            g.he[g.heidtoindex[g.he[heindex].opid]].vin = g.v[lastindex].vid;
            g.update_half_edge(g.he[heindex].id);
            g.update_half_edge(g.he[heindex].opid);
        }

        //std::cout <<" deleting ne vertex" <<endl;
        g.delete_vertex(newvid);

        //std::cout <<" deleted , updating index" <<endl;
        //g.update_index();
        //std::cout << "g.Nv " << g.Nv <<endl;
        // std::cout << "fusion not accepted updating index here !!!!!!!!!!!! "<< endl;
//        std::cout << "updating index after deleting vertex in fusion (l 3233)" << std::endl;
        g.update_index();

        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
        {

            //std::cout <<" *it"<< *it <<endl;
            if (*it != newvid)
            {
                g.update_neigh_vertex(*it);
            }
        }
        g.update_neigh_vertex(g.Nvlast - 1);
        int vindex0 = g.vidtoindex[g.Nvlast - 1];
        if (g.v[vindex0].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
            {
                g.update_neigh_vertex(*it);
            }
        }
        g.update_neigh_vertex(g.Nvlast - 2);
        vindex0 = g.vidtoindex[g.Nvlast - 2];
        if (g.v[vindex0].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
            {
                g.update_neigh_vertex(*it);
            }
        }

        //g.check_odd_neigh();
        delete vtxi;
        delete vtxj;
        vecupdate.clear();
        return 0;
    }
    return -1;
}

int MC::attempt_wedge_fission(System &g)
{
    //std::cout << "in attempt wedge fission  " << endl;
    int vid0 = -1;

    if (g.boundary.size() == 0)
    {
        std::cout << "what ! attempt_wedge_fission!" << endl;
        std::exit(-1);
    }

    //std::cout << "000000000000000000000000000000000000"<<endl;
    //std::cout << "00 in wedge fission g.boundary.size()" << g.boundary.size() <<endl;
    int ind = gsl_rng_uniform_int(rg, g.boundary.size());

    int heid0 = g.boundary[ind];
    int heindex0 = g.heidtoindex[heid0];

    int bi = g.he[heindex0].boundary_index;

    //std::cout << "00 Starting wedge Fission  heid0 " << heid0 <<" boundary index is " << g.he[heindex0].boundary_index << endl;

    if (gsl_rng_uniform(rg) < .5)
    {
        vid0 = g.he[heindex0].vin;
        //std::cout << " wedge Fission  vin " << vid0 << endl;
        if (g.is_bond_in_boundary(heid0) > 0)
        { //std::cout << "isbound_in"<<endl;
            return (-1);
        }
    }
    else
    {
        vid0 = g.he[heindex0].vout;
        //std::cout << " wedge Fission  vin " << vid0 <<  endl;
        if (g.is_bond_out_boundary(heid0) > 0)
        { //std::cout << "isbound_out"<<endl;
            return (-1);
        }
    }

    if (g.v[g.vidtoindex[vid0]].doubleboundary != -1)
    { //std::cout <<"doubleboundary"<<endl;
        return -1;
    } // vertex should not be double boundary
    // if  other side is also bound retuen -1;
    //if (g.Test_assembly==1) {
    //    vid0=6;
    //}

    int vindex0 = g.vidtoindex[vid0];
    if (g.is_bond_vboundary(vid0) > 0)
    {
        //std::cout << "00 no wedge fission of vertex Bound!  " << vid0 <<endl;
        return (-1);
    }

    int nextidboundary0 = g.v[vindex0].heboundaryoutid;
    int previdboundary0 = g.he[g.heidtoindex[nextidboundary0]].previd_boundary;
    //std::cout << "00 wedge fission of vertex  " << vid0 <<endl;
    //std::cout << "in wedge fission Nv is " << g.Nv << " Nvlast is " << g.Nvlast <<endl;

    // vid0's doubleboundary==-1 check above is meant to guarantee vid0 isn't
    // a boundary-loop junction, but that flag is only ever set for vertices
    // touched by exactly 2 boundary edges (see update_boundary()); a vertex
    // touched by 3+ loops reads as doubleboundary==-1 too. In that case
    // heboundaryoutid may not even be on heid0's own loop. Nothing has been
    // mutated yet, so it's safe to just reject rather than proceed on a
    // mismatched loop.
    if (g.he[g.heidtoindex[nextidboundary0]].boundary_index != bi)
    {
        return -1;
    }

    if (g.v[vindex0].hein.size() < 4)
    { //std::cout << "hein<4" <<endl;
        return (-1);
    }

    // choose where to break ->xid
    int indhe = gsl_rng_uniform_int(rg, g.v[vindex0].hein.size());

    int xid = g.v[vindex0].hein[indhe];

    int xindex = g.heidtoindex[xid];
    int xidopid = g.he[xindex].opid;
    int xidnextid = g.he[xindex].nextid;
    int xidprevid = g.he[xindex].previd;

    //std::cout << "00 in wedge fission xid is " << xid << "xidopid is" << xidopid  <<endl;
    if (g.is_boundary(xid) > 0 || g.is_boundary(xidopid) > 0)
    {
        //std::cout << "fission return -1 111"<<endl;
        return -1;
    }

    if (xidnextid == -1)
    {
         std::cout << " why xidnextid  is -1" << endl;
        std::exit(-1);
    }
    int xidopidnext = g.he[g.heidtoindex[xidnextid]].opid;
    if (g.is_boundary(xidopidnext) > 0)
    {
        //std::cout << "fission return -1 222"<<endl;
        return -1;
    }

    if (g.is_vboundary(g.he[xindex].vin) > 0 || g.is_vboundary(g.he[g.heidtoindex[xidnextid]].vout) > 0)
    {
        //std::cout << "fission return -1 333"<<endl;
        return -1;
    }

    /* starting fission */

    //std::cout << "fission of vertex  " << vid0 <<endl;

    // saving neighbors of this
    vector<int> vecupdate;
    int vindextemp = g.vidtoindex[vid0];
    for (vector<int>::iterator it = g.v[vindextemp].vneigh.begin(); it != g.v[vindextemp].vneigh.end(); ++it)
    {
        vecupdate.push_back(*it);
    }

    double e1 = 0;
    //energy of initial configuration
    //e1 += g.vertex_energy(vid0);
    e1 += g.compute_energy();

    e1 += g.find_dg(g.he[g.heidtoindex[xid]].type, g.he[g.heidtoindex[xidnextid]].type, g.he[g.heidtoindex[xidnextid]].din);
    //int breakprevxid=-1;
    //int breaknextprev=-1;
    if (gsl_rng_uniform(rg) < .5)
    { //BREAK prev- this
        // breakprevxid=g.he[g.heidtoindex[xidprevid]].vout;
        e1 += g.find_dg(g.he[g.heidtoindex[xidprevid]].type, g.he[g.heidtoindex[xid]].type, g.he[g.heidtoindex[xid]].din);
        g.he[g.heidtoindex[xidprevid]].nextid = -1;
        g.he[g.heidtoindex[xid]].previd = -1;
        //std::cout << "00 Fission Breaking bond between xidprevid " << xidprevid << " and xid " << xid << endl;
        //add a flag here
    }
    else
    {
        //breaknextprev=g.he[g.heidtoindex[xidnextid]].vout;
        //BREAK next-prev
        e1 += g.find_dg(g.he[g.heidtoindex[xidnextid]].type, g.he[g.heidtoindex[xidprevid]].type, g.he[g.heidtoindex[xidprevid]].din);
        g.he[g.heidtoindex[xidnextid]].nextid = -1;
        g.he[g.heidtoindex[xidprevid]].previd = -1;
        //std::cout << "00 Fission Breaking bond between xidnext " << xidnextid << " and xidprevid " << xidprevid << endl;
    }

    // BREAK xid-next
    //std::cout << "00 Fission Breaking bond between xid " << xid << " and xidnextid " << xidnextid << endl;
    g.he[g.heidtoindex[xid]].nextid = -1;
    g.he[g.heidtoindex[xidnextid]].previd = -1;

    int newvid1 = -1;
    int newvid2 = -1;

    double *newv1 = new double[3];
    double *newv2 = new double[3];
    double *tempv = new double[3]; // this is vector from this to new_moved

    g.move_p(g.v[vindex0].co, newv1, rg); // move one in one direction //

    //std::cout << "veclen(g.v[vindex0].co, tempv) " << veclen(g.v[vindex0].co, newv1) <<endl<<endl;

    subvec(g.v[vindex0].co, newv1, tempv); //find connection vector

    //std::cout << "norm(tempv) " << norm(tempv) <<endl<<endl;

    subvec(tempv, g.v[vindex0].co, newv2);

    //double dis1=veclen(g.v[vindex0].co,newv2);
    //std::cout<< " distance of g.v[vindex0].co,newv2 " << dis1 <<endl<<endl;

    //double dis=veclen(newv1,newv2);
    //std::cout<< " distance of two new vertex " << dis <<endl<<endl;

    int xidnextopindex = g.heidtoindex[g.he[g.heidtoindex[xidopid]].nextid];
    double len1 = veclen(g.he[xidnextopindex].hecent, newv1);

    double len2 = veclen(g.he[xidnextopindex].hecent, newv2);

    //std::cout << "len1 is "<< len1 << " len2 is " << len2 <<endl;

    /* store old vtx */
    VTX *vtxi;
    vtxi = new VTX;
    g.save_vtx(vid0, vtxi);

    //std::cout << "vtxi updated hein vtxi->hein.size()" <<vtxi->hein.size() <<endl;

    g.add_vertex(newv1);
    g.add_vertex(newv2);

    //std::cout << "in wedge fission Nv is " << g.Nv << " Nvlast is " << g.Nvlast <<endl;
    if (len1 <= len2)
    {
        newvid1 = g.Nvlast - 2; //xid->yid.vout
        newvid2 = g.Nvlast - 1; //xidnextid->zid.vin
    }
    else
    {
        newvid1 = g.Nvlast - 1;
        newvid2 = g.Nvlast - 2;
    }

    delete[] newv1;
    delete[] newv2;
    delete[] tempv;

    /* transfer edges to new vertices newvid1*/
    int yid = xid;
    int yidopid = g.he[g.heidtoindex[yid]].opid;
    while (true)
    {
        if (g.is_boundary(yidopid) > 0)
        { //std::cout << "yid  shoul be -1" << yid <<endl;
            break;
        };
        g.v[g.vidtoindex[newvid1]].hein.push_back(yid);
        yidopid = g.he[g.heidtoindex[yid]].opid;

        g.he[g.heidtoindex[yid]].vout = newvid1;
        g.he[g.heidtoindex[yidopid]].vin = newvid1;
        g.update_half_edge(yid);
        g.update_half_edge(yidopid);

        yid = g.he[g.heidtoindex[yidopid]].previd;
    }
    //std::cout << " newvid1 updated" <<endl;

    /* transfer edges to new vertices newvid2 */
    int zid = xidnextid;
    int zidopid = -1; //g.he[g.heidtoindex[yid]].opid;
    while (true)
    {

        zidopid = g.he[g.heidtoindex[zid]].opid;
        g.v[g.vidtoindex[newvid2]].hein.push_back(zidopid);

        g.he[g.heidtoindex[zid]].vin = newvid2;
        g.he[g.heidtoindex[zidopid]].vout = newvid2;
        g.update_half_edge(zid);
        g.update_half_edge(zidopid);

        zid = g.he[g.heidtoindex[zidopid]].nextid;
        if (zid == -1)
        { //std::cout << "zid  is -1" << zid <<endl;
            break;
        }
    }

    //std::cout << "00 now delete the vertex wedge fission" <<endl;

    g.delete_vertex(vid0);

    //g.update_boundary(); /test !!!!!!!!!!!!!!!!!!!!!!!!!!!!! 0425
    // calculate energy

    g.update_normals();

    //std::cout << "00 normals calculated wedge fission" <<endl;
    double e2 = 0;
    //energy of final

    //g.update_excluder_top_vertex(newvid2);
    //g.update_excluder_top_vertex(newvid1);
    //e2 += g.vertex_energy(newvid1);
    //e2 += g.vertex_energy(newvid2);
    e2 += g.compute_energy();

    //double vp = 1; //4 / 3. * 4 * M_PI * g.xi * g.xi * g.xi;
    double vp = g.l_thermal_kappa * g.l_thermal_kappa * g.l_thermal_kappa;
    double de = e2 - e1;
    double crit = exp(-de / g.T) * (vp * 2);
    if (g.Test_assembly == 1)
    {
        crit = 1;
    }

    int overlapflag = -1;

//    std::cout << "updating index in wedge fission (l 3547)" << std::endl;
    g.update_index();
    //std::cout << "00 indices updated wedge fission" <<endl;
    // update old neighbors
    for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
    {

        if (*it != vid0)
            g.update_neigh_vertex(*it);
    }

    //update new and neighbors
    g.update_neigh_vertex_and_neigh(g.Nvlast - 2);
    g.update_neigh_vertex_and_neigh(g.Nvlast - 1);

    if (g.check_overlap_g(g.Nvlast - 1) < 0)
    {
        overlapflag = 1;
    }
    else if (g.check_overlap_g(g.Nvlast - 2) < 0)
    {
        overlapflag = 1;
    }
    else
    {
        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
        {

            if (g.check_overlap_g(*it) < 0)
            {
                overlapflag = 1;
            }
        }
    }

    // never leave a vertex with a single dimer (rejected like an overlap)
    if (vertex_degree(g, newvid1) < 2 || vertex_degree(g, newvid2) < 2)
        overlapflag = 1;
    if (gsl_rng_uniform(rg) < crit && overlapflag == -1)
    {
        std::cout << "wedge fission accepted added vid " << newvid1 << " " << newvid2 << endl;
        //std::cout << "#############" << endl;

        //update boundary index
        g.he[g.heidtoindex[xid]].boundary_index = bi; //this is hein of vid0
        g.he[g.heidtoindex[xidprevid]].boundary_index = bi;
        g.he[g.heidtoindex[xidnextid]].boundary_index = bi;

        //update nextid_boundary
        g.he[g.heidtoindex[nextidboundary0]].previd = -1;
        g.he[g.heidtoindex[previdboundary0]].nextid = -1;
        std::cout << "nextidboundary0 " << nextidboundary0 << " previdboundary0 " << previdboundary0 << endl;
        std::cout << " xid " << xid << " xidnextid " << xidnextid << " xidprevid " << xidprevid << endl;
        g.set_prev_next_boundary(xid, nextidboundary0);
        g.set_prev_next_boundary(previdboundary0, xidnextid);
        g.set_prev_next_boundary(xidprevid, xid);
        g.set_prev_next_boundary(xidnextid, xidprevid);

        delete vtxi;
        //g.check_odd_neigh();
        return 1;
    }
    else // if not accepted put things back
    {

        //vector<int> vecupdate;
        int vindextemp = g.vidtoindex[g.Nvlast - 1];
        if (g.v[vindextemp].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindextemp].vneigh.begin(); it != g.v[vindextemp].vneigh.end(); ++it)
            {
                vecupdate.push_back(*it);
            }
        }
        vindextemp = g.vidtoindex[g.Nvlast - 2];
        if (g.v[vindextemp].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindextemp].vneigh.begin(); it != g.v[vindextemp].vneigh.end(); ++it)
            {
                vecupdate.push_back(*it);
            }
        }
        //std::cout << "wedge fission not accepted " << endl; // now move things back to what it was

        g.add_vertex(vtxi->co);
        //update added neighbors

        //std::cout << "vtxi is added back -- updating indices g.Nvlast " << g.Nvlast  << " g.Nv "<< g.Nv <<endl;

        int lastindex = g.vidtoindex[g.Nvlast - 1];

        for (vector<int>::iterator ithe = vtxi->hein.begin(); ithe != vtxi->hein.end(); ++ithe)
        {
            g.v[lastindex].hein.push_back(*ithe);
            int heindex = g.heidtoindex[*ithe];
            g.he[heindex].vout = g.v[lastindex].vid;
            g.he[g.heidtoindex[g.he[heindex].opid]].vin = g.v[lastindex].vid;

            g.update_half_edge(g.he[heindex].id);
            g.update_half_edge(g.he[heindex].opid);
            //std::cout << " heid is " << g.he[heindex].id <<endl;
            //std::cout << " heid opid is " << g.he[heindex].opid <<endl;
        }

        g.set_prev_next(xid, xidprevid, xidnextid);
        g.set_prev_next(xidprevid, xidnextid, xid);
        g.set_prev_next(xidnextid, xid, xidprevid);

        int newvindex1 = g.vidtoindex[newvid1];
        int newvindex2 = g.vidtoindex[newvid2];
        //std::cout << " try deleting BEFORE!!!!! putting back the xtzi" <<endl;
        if (newvindex1 > newvindex2)
        {
            g.delete_vertex(g.v[newvindex1].vid);
            g.delete_vertex(g.v[newvindex2].vid);
        }
        else
        {
            g.delete_vertex(g.v[newvindex2].vid);
            g.delete_vertex(g.v[newvindex1].vid);
        }
        //std::cout << "00 no fission updating neighbor list"<<endl;
        //UPDATE INDICES

        //std::cout << "0000 fission" <<endl;
//        std::cout << "updating index in wedge fission (l 3669" << std::endl;
        g.update_index();
        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
        {

            //std::cout <<" *it"<< *it <<endl;
            if ((*it != newvid1) && (*it != newvid2))
            {
                g.update_neigh_vertex(*it);
            }
        }

        //std::cout << "00 in wedge fission now update geometry" <<endl;

        g.update_geometry_vertex(g.vidtoindex[g.Nvlast - 1]);
        g.update_normals_vertex(g.vidtoindex[g.Nvlast - 1]);

        g.update_neigh_vertex_and_neigh(g.Nvlast - 1);

        /*
            g.check_odd_neigh();
            
            for (unsigned int i = 0; i < g.v.size(); i++)
            {    
                if (g.check_overlap_g(g.v[i].vid) < 0) { 
                    
                    dump_lammps_data_file(g, 5555555);
                    std::cout << "after move vertex" <<endl;
                    std::cout <<"OVERLAP vid " << g.v[i].vid << "vindex is " << g.vidtoindex[g.v[i].vid] << endl;
                    //g.find_overlap_g(g.v[ind].vid);
                    std::exit(-1); 
                } 
            } */
        vecupdate.clear();
        delete vtxi;
        return 0;
    }

    return -1;
}


int MC::attempt_change_edge_type_tri(System &g, int heid0)
{
    //std::cout << "inin attempt change type"<<endl;
    if (g.Nhe!=6) {
        std::cout <<"error not triangle in attempt_change_edge_type_tri"<<endl;
        std::exit(-1);
    }

    //we are dealing with inner triangle so look at the opid
    int heindex0 = g.heidtoindex[g.he[g.heidtoindex[heid0]].opid];
    int nextid0 = g.he[heindex0].nextid; // indexd of next of opposite edge
    int previd0 = g.he[heindex0].previd; // indexd of prev of opposite edge

    if (nextid0 == -1 || previd0==-1)
    {
        
        
        std::cout<< "error wrong triangle"<<endl;
        std::exit(-1);
    }
  

    //g.update_half_edge(heid0);
    //g.update_half_edge(g.he[heindex0].opid);

    //in this function heindex is the opposite of the heid 
    //inner triangle is set then oppsit hakf edges are set

    int newtype = -1;
    int next_newtype=-1;
    int prev_newtype=-1;

    //type selection:
    int newtypeselector = gsl_rng_uniform_int(rg, 6);

    switch (newtypeselector)
    {
    case 0: // 0 can be selected for drug now keep it to 3 
        {
        newtype=3;
        next_newtype=3;
        prev_newtype=3;
        }
        break;
    case 1: 
        {
        newtype=1;
        next_newtype=2;
        prev_newtype=0;
        }
        break;
    case 2: 
        {
        newtype=2;
        next_newtype=0;
        prev_newtype=1;
        }
        break;
    case 3: 
        {
        newtype=3;
        next_newtype=1;
        prev_newtype=2;
        }
        break;
    case 4: 
        {
        newtype=3;
        next_newtype=3;
        prev_newtype=3;
        }
        break;
    case 5: 
        {
        newtype=3;
        next_newtype=3;
        prev_newtype=3;
        }
        break;

    }

    //now save energy
    //3 binding energies and 3 dimer_bending 
    
    



    int nextindex0 = g.heidtoindex[nextid0];
    int nexttype = g.he[nextindex0].type;

    int previndex0 = g.heidtoindex[previd0];
    int prevtype = g.he[previndex0].type;

    int heidtype = g.he[heindex0].type;

    
    double e1 = 0;

    
    e1 += g.find_dg(heidtype, nexttype, g.he[nextindex0].din);
    e1 += g.dimer_bend_energy(heindex0);
    
    e1 += g.find_dg(prevtype, heidtype, g.he[heindex0].din);
    e1 += g.dimer_bend_energy(previndex0);
    
    e1 += g.find_dg(nexttype, prevtype,g.he[previndex0].din);
    e1 +=  g.dimer_bend_energy(nextindex0);

   
    //change type
    g.he[heindex0].type = newtype;
    g.he[nextindex0].type = next_newtype;
    g.he[previndex0].type = prev_newtype;

    double e2 = 0;
    e1 += g.find_dg(newtype, next_newtype, g.he[nextindex0].din);
    e1 += g.dimer_bend_energy(heindex0);
    
    e1 += g.find_dg(prev_newtype, newtype, g.he[heindex0].din);
    e1 += g.dimer_bend_energy(previndex0);
    
    e1 += g.find_dg(next_newtype, prev_newtype,g.he[previndex0].din);
    e1 +=  g.dimer_bend_energy(nextindex0);


    

    double de = e2 - (g.mu[newtype] + g.mu[next_newtype] +g.mu[prev_newtype])  - (e1 - g.mu[heidtype] +g.mu[nexttype] + g.mu[prevtype]) ;
    double crit = exp(-de / g.T);
    if (gsl_rng_uniform(rg) < crit)
    {
        //std::cout <<" change accepted";
        //update_opposite
        for (vector<HE>::iterator ithe = g.he.begin(); ithe != g.he.end(); ++ithe)
        {
            if (ithe->nextid!=-1 && ithe->previd!=-1)
                {
                    switch (ithe->type)
                    {
                    case 0:
                        g.he[g.heidtoindex[ithe->opid]].type=3;
                        break;
                    case 1:
                        g.he[g.heidtoindex[ithe->opid]].type=2;
                        break;
                    case 2:
                        g.he[g.heidtoindex[ithe->opid]].type=1;
                        break;
                    case 3:
                        g.he[g.heidtoindex[ithe->opid]].type=0;
                        break;
                    
                    default:
                        break;
                    }
                }
        }


        return newtype;
    }
    else
    {
        // back to old type
        g.he[heindex0].type = heidtype; 
        g.he[nextindex0].type = nexttype; 
        g.he[previndex0].type = prevtype;
        g.update_half_edge(heid0);
        g.update_half_edge(g.he[heindex0].opid);
        g.update_normals_vertex(g.vidtoindex[g.he[heindex0].vin]);
        g.update_normals_vertex(g.vidtoindex[g.he[nextindex0].vin]);
        //std::cout << " change_type not accepted"<<endl;
        return -1;
    }
}



int MC::attempt_change_edge_type(System &g, int heid0)
{
    //std::cout << "inin attempt change type"<<endl;
    int newtype = -1;
    int newoptype = -1;
    newtype = gsl_rng_uniform_int(rg, 4);

    int heindex0 = g.heidtoindex[heid0];
    int oldtype = g.he[heindex0].type;

    int heopindex0 = g.heidtoindex[g.he[heindex0].opid]; // indexd of opposite edge
    int optype = g.he[heopindex0].type;

    if (oldtype == 3 || oldtype == 0)
    {
        if (g.he[heindex0].din == 1 || g.he[heopindex0].din == 1)
        {
            return -1;
        }
        if (g.he[heindex0].nextid != -1)
        {
            if (g.he[g.heidtoindex[g.he[heindex0].nextid]].din == 1)
                return -1;
        }
        if (g.he[heopindex0].nextid != -1)
        {
            if (g.he[g.heidtoindex[g.he[heopindex0].nextid]].din == 1)
                return -1;
        }
    }

    if (oldtype == newtype)
        return -1;
    if (newtype == 0)
    {
        newoptype = 3;
    }
    else if (newtype == 3)
    {
        newoptype = 0;
    }
    else if (newtype == 2)
    {
        newoptype = 1;
    }
    else if (newtype == 1)
    {
        newoptype = 2;
    }

    //std::cout << "edge heid0  "  << heid0 <<"heindex0 "<< heindex0 << "opid " << g.he[heindex0].opid <<endl;
    double e1 = 0;

    g.update_half_edge(heid0);
    g.update_half_edge(g.he[heindex0].opid);

    int nextid0 = g.he[heindex0].nextid; // indexd of next  edge

    if (nextid0 != -1)
    {
        int nextindex0 = g.heidtoindex[nextid0];
        int nexttype = g.he[nextindex0].type;
        e1 += g.find_dg(oldtype, nexttype, g.he[nextindex0].din);
        e1 += g.bend_energy(nextindex0);
    }
    //std::cout << "one  " <<endl;
    int previd0 = g.he[heindex0].previd; // indexd of prev  edge
    if (previd0 != -1)
    {
        int previndex0 = g.heidtoindex[previd0];
        int prevtype = g.he[previndex0].type;
        e1 += g.find_dg(prevtype, oldtype, g.he[heindex0].din);
        e1 += g.bend_energy(previndex0) + g.dimer_bend_energy(previndex0);
    }

    //std::cout << "222  " <<endl;

    int nextopid0 = g.he[heopindex0].nextid; // id of next of opposite edge
    if (nextopid0 != -1)
    {
        int nextopindex0 = g.heidtoindex[nextopid0]; // id of prev of opposite edge
        int opnexttype = g.he[nextopindex0].type;
        e1 += g.find_dg(optype, opnexttype, g.he[nextopindex0].din);
        e1 += g.bend_energy(nextopindex0);
    }
    //std::cout << "333  " <<endl;
    int prevopid0 = g.he[heopindex0].previd;
    if (prevopid0 != -1)
    {
        int prevopindex0 = g.heidtoindex[prevopid0];
        int opprevtype = g.he[prevopindex0].type;
        e1 += g.find_dg(opprevtype, optype, g.he[heopindex0].din);
        e1 += g.bend_energy(prevopindex0) + g.dimer_bend_energy(prevopindex0);
    }

    e1 += g.bend_energy(heindex0);
    e1 += g.dimer_bend_energy(heindex0) + g.dimer_bend_energy(heopindex0);

    //std::cout << "333  " <<endl;

    /*if (oldtype == 1 || oldtype == 2)
        {
            if (gsl_rng_uniform(r) < 0.5)
            {
                newtype = 0;
                newoptype = 3;
            }
            else
            {
                newtype = 3;
                newoptype = 0;
            }
        }
        else if (oldtype == 3 || oldtype == 0)
        {
            if (gsl_rng_uniform(r) < 0.5)
            {
                newtype = 1;
                newoptype = 2;
            }
            else
            {
                newtype = 2;
                newoptype = 1;
            }
        }*/

    g.he[heindex0].type = newtype;
    g.he[heopindex0].type = newoptype;

    double e2 = g.bend_energy(heindex0);
    e2 += g.dimer_bend_energy(heindex0) + g.dimer_bend_energy(heopindex0);
    if (nextid0 != -1)
    {
        int nextindex0 = g.heidtoindex[nextid0];
        int nexttype = g.he[nextindex0].type;
        e2 += g.find_dg(newtype, nexttype, g.he[nextindex0].din);
        e2 += g.bend_energy(nextindex0);
    }
    //e2+=g.find_dg(newtype,nexttype,g.he[nextindex0].din);
    if (previd0 != -1)
    {
        int previndex0 = g.heidtoindex[previd0];
        int prevtype = g.he[previndex0].type;
        e2 += g.find_dg(prevtype, newtype, g.he[heindex0].din);
        e2 += g.bend_energy(previndex0) + g.dimer_bend_energy(previndex0);
    }
    //e2+=g.find_dg(prevtype,newtype,g.he[heindex0].din);
    if (nextopid0 != -1)
    {
        int nextopindex0 = g.heidtoindex[nextopid0]; // id of prev of opposite edge
        int opnexttype = g.he[nextopindex0].type;
        e2 += g.find_dg(newoptype, opnexttype, g.he[nextopindex0].din);
        e2 += g.bend_energy(nextopindex0);
    }

    if (prevopid0 != -1)
    {
        int prevopindex0 = g.heidtoindex[prevopid0];
        int opprevtype = g.he[prevopindex0].type;
        e2 += g.find_dg(opprevtype, newoptype, g.he[heopindex0].din);
        e2 += g.bend_energy(prevopindex0) + g.dimer_bend_energy(prevopindex0);
    }
    //e2+=g.find_dg(newoptype,opnexttype,g.he[nextopindex0].din);
    //e2+=g.find_dg(opprevtype,newoptype,g.he[heopindex0].din);

    double de = e2 - g.mu[newtype] - (e1 - g.mu[oldtype]);
    double crit = exp(-de / g.T);
    if (gsl_rng_uniform(rg) < crit)
    {
        //std::cout <<" change accepted";
        return newtype;
    }
    else
    {
        g.he[heindex0].type = oldtype; // back to old type
        g.he[heopindex0].type = optype;
        g.update_half_edge(heid0);
        g.update_half_edge(g.he[heindex0].opid);
        //std::cout << " change_type not accepted"<<endl;
        return -1;
    }
}

/* Intradimer free energy of a holo edge relative to apo, for its
 * quasi-equivalent type: dgintraCD for types 0/3, dgintraAB for types 1/2. */
double MC::intradimer_free_energy(System &g, int heindex)
{
    int type = g.he[heindex].type;
    return (type == 0 || type == 3) ? g.dgintraCD : g.dgintraAB;
}

/* Free energy of the holo state of an edge relative to apo: dG_apoholo plus
 * the intradimer term. Used by the apo/holo switch. */
double MC::holo_free_energy(System &g, int heindex)
{
    return g.dG_apoholo + intradimer_free_energy(g, heindex);
}

/* Attempt to switch the apo/holo conformational state of an edge (both
 * halfedges of the pair, which always carry the same state). This is
 * independent of the AB/CD quasi-equivalent type (g.he[].type), so the
 * type-dependent binding/bend energies are unaffected. It does change the
 * equilibrium bond length (g.l0 vs g.l0h), so the Metropolis criterion includes
 * the resulting change in stretch (strain) energy of the edge, plus the
 * conformational free energy difference g.dG_apoholo. Stretch energy is
 * counted as in System::compute_energy (half from each halfedge). */
int MC::attempt_switch_apo_holo(System &g, int heid0)
{
    int heindex0 = g.heidtoindex[heid0];
    int heopindex0 = g.heidtoindex[g.he[heindex0].opid];

    bool oldholo = g.he[heindex0].holo;
    bool newholo = !oldholo;

    int type0 = g.he[heindex0].type;
    int cls = (type0 == 0 || type0 == 3) ? 1 : 0;
    int npartners, nholo;
    contact_partners(g, heindex0, npartners, nholo);
    switch_attempts[cls][oldholo ? 1 : 0][npartners][nholo]++;

    double dgholo = holo_free_energy(g, heindex0);

    double mu_old = oldholo ? -dgholo : 0.0;
    double mu_new = newholo ? -dgholo : 0.0;

    double estretch_old = 0.5 * (g.stretch_energy(heindex0) + g.stretch_energy(heopindex0));
    g.he[heindex0].holo = newholo;
    g.he[heopindex0].holo = newholo;
    double estretch_new = 0.5 * (g.stretch_energy(heindex0) + g.stretch_energy(heopindex0));

    double de = (estretch_new - estretch_old) - mu_new - (-mu_old);
    double crit = exp(-de / g.T);
    if (gsl_rng_uniform(rg) < crit)
    {
        switch_accepts[cls][oldholo ? 1 : 0][npartners][nholo]++;
        return (int)newholo;
    }
    else
    {
        g.he[heindex0].holo = oldholo;
        g.he[heopindex0].holo = oldholo;
        return -1;
    }
}

/* The distinct dimers that the dimer of halfedge heindex has a contact with
 * (nextid/previd of either of its halfedges; at most 4), and how many of them
 * are holo. Used for the switch statistics. */
void MC::contact_partners(System &g, int heindex, int &npartners, int &nholo)
{
    int opindex = g.heidtoindex[g.he[heindex].opid];
    int self = std::min(g.he[heindex].id, g.he[heindex].opid);
    int ids[4] = {g.he[heindex].nextid, g.he[heindex].previd, g.he[opindex].nextid, g.he[opindex].previd};
    std::set<int> partners; // each dimer labelled by its lower halfedge id
    for (int id : ids)
    {
        if (id == -1)
            continue;
        int d = std::min(id, g.he[g.heidtoindex[id]].opid);
        if (d != self)
            partners.insert(d);
    }
    npartners = partners.size();
    nholo = 0;
    for (int d : partners)
        if (g.he[g.heidtoindex[d]].holo)
            nholo++;
}

/* One line of apoholo_switch.dat: the sweep, the current number of AB and CD
 * dimers and how many are holo, then the cumulative switch attempts and
 * acceptances (switch_attempts / switch_accepts, flattened in the order of the
 * header written by LabBench::run). */
void MC::dump_switch_stats(System &g, FILE *f, int sweep)
{
    int nab = 0, nab_holo = 0, ncd = 0, ncd_holo = 0;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        if (it->id > it->opid)
            continue; // one halfedge per dimer
        bool cd = (it->type == 0 || it->type == 3);
        (cd ? ncd : nab)++;
        if (it->holo)
            (cd ? ncd_holo : nab_holo)++;
    }
    fprintf(f, "%d,%d,%d,%d,%d", sweep, nab, nab_holo, ncd, ncd_holo);
    for (int which = 0; which < 2; which++)
        for (int c = 0; c < 2; c++)
            for (int d = 0; d < 2; d++)
                for (int n = 0; n < 5; n++)
                    for (int k = 0; k <= n; k++)
                        fprintf(f, ",%lld", which == 0 ? switch_attempts[c][d][n][k] : switch_accepts[c][d][n][k]);
    fprintf(f, "\n");
    fflush(f);
}

/* Apo/holo state of dimers added by the add moves. Each new edge (given by one
 * of its halfedge ids; the opposite is set too) is proposed apo or holo with
 * probability 1/2. Call this after the edges exist but before their stretch
 * energy is evaluated. Returns the conformational free energy of the new edges
 * (see conf_free_energy), which must be added
 * to the move's de, and sets proposal_factor = 2^n, which must multiply the
 * acceptance criterion to cancel the 1/2 selection probability (the reverse
 * removal move is deterministic in the state). */
double MC::propose_new_edge_states(System &g, const std::vector<int> &heids, double &proposal_factor)
{
    double dg_conf = 0;
    proposal_factor = 1;
    for (int heid : heids)
    {
        int heindex = g.heidtoindex[heid];
        bool holo = (gsl_rng_uniform(rg) < 0.5);
        g.he[heindex].holo = holo;
        g.he[g.heidtoindex[g.he[heindex].opid]].holo = holo;
        if (holo)
            dg_conf += intradimer_free_energy(g, heindex);
        proposal_factor *= 2;
    }
    return dg_conf;
}

/* Conformational free energy of the given edges (one halfedge id per edge):
 * the intradimer term (dgintraAB/CD) per holo edge. dG_apoholo is not counted:
 * a dimer keeps its apo/holo state when it leaves or joins the structure, so
 * dG_apoholo only affects switching (attempt_switch_apo_holo), and mu is the
 * reservoir chemical potential of a dimer in either state. Removal moves
 * subtract this from de; it is the same quantity propose_new_edge_states adds
 * for the reverse addition. */
double MC::conf_free_energy(System &g, const std::vector<int> &heids)
{
    double dg_conf = 0;
    for (int heid : heids)
    {
        int heindex = g.heidtoindex[heid];
        if (g.he[heindex].holo)
            dg_conf += intradimer_free_energy(g, heindex);
    }
    return dg_conf;
}

/***** This function : ***********************/
/* two halfedges will bind and a doubleboundary vertex will be created. */
/* boundary edges should be updated */
/*************************************/
int MC::attempt_fusion(System &g)
{
    //std::cout << "in attempt_fusion " << endl;
    //if (is_bond_vboundary(vid0)>0) return -1;

//    std::cout << "updating index in attemtp fusion (l 4085)" << std::endl;
    g.update_index();
    //std::cout << " Starting Fusion g.Nv " << g.Nv << endl;
    g.update_fusion_pairs_he();

    if (g.fusionhe.size() == 0)
    {
        return -1;
    }

    /*for (vector<int>::iterator it = g.fusionwedgehe.begin(); it != g.fusionwedgehe.end(); ++it)
        {
            int heindex00=g.heidtoindex[*it];
            std::cout<< " he is " << *it << " he_prev_wedge_fusion_heid " << g.he[heindex00].prev_wedge_fusion_heid << endl;
            std::cout<< " he is " << *it << " he_next_wedge_fusion_heid " << g.he[heindex00].next_wedge_fusion_heid << endl;
            std::cout<< " he is " << *it << " he_prev_fusion_heid " << g.he[heindex00].prev_fusion_heid << endl;
            std::cout<< " he is " << *it << " he_next_fusion_heid " << g.he[heindex00].next_fusion_heid << endl;
        }

    for (vector<int>::iterator it = g.fusionhe.begin(); it != g.fusionhe.end(); ++it)
        {
            int heindex00=g.heidtoindex[*it];
            if (g.he[heindex00].prev_wedge_fusion_heid!=-1) std::cout<< " In fusion he is " << *it << " he_prev_wedge_fusion_heid " << g.he[heindex00].prev_wedge_fusion_heid << endl;
            if (g.he[heindex00].next_wedge_fusion_heid!=-1) std::cout<< " In fusion he is " << *it << " he_next_wedge_fusion_heid " << g.he[heindex00].next_wedge_fusion_heid << endl;
            if (g.he[heindex00].prev_fusion_heid!=-1) std::cout<< " In fusion he is " << *it << " he_prev_fusion_heid " << g.he[heindex00].prev_fusion_heid << endl;
            if (g.he[heindex00].next_fusion_heid!=-1) std::cout<< " In fusion he is " << *it << " he_next_fusion_heid " << g.he[heindex00].next_fusion_heid << endl;
            //dump_restart_lammps_data_file(g,11111111);
            //std::cout << "exit for now"<<endl;
            //std::exit(-1);
        }*/

    int ind = gsl_rng_uniform_int(rg, g.fusionhe.size());
    int heid0 = g.fusionhe[ind];
    //std::cout << "heid for fusion " << heid0 <<endl;
    //if (g.Test_assembly==1) { heid0=}

    int heindex0 = g.heidtoindex[heid0];
    //if v[vindex0].vneigh.size()==0) return -1;
    int vidi = -1;
    int vidj = -1;
    int heid_next = -1;
    int heid_prev = -1;
    int heindex_prev = -1;
    int heindex_next = -1;
    if ((g.he[heindex0].prev_fusion_heid == -1) && (g.he[heindex0].next_fusion_heid == -1))
    {
        std::cout << "WRONG choice in fusions" << endl;
        std::exit(-1);
        return -1;
    }
    else if ((g.he[heindex0].prev_fusion_heid != -1) && (g.he[heindex0].next_fusion_heid != -1))
    { // if has both choose randomly
        if (gsl_rng_uniform(rg) < .5)
        { // with prev
            heindex_next = heindex0;
            heindex_prev = g.heidtoindex[g.he[heindex_next].prev_fusion_heid];
            vidi = g.he[heindex_next].vin;
            vidj = g.he[heindex_prev].vout;
        }
        else
        {
            heindex_prev = heindex0;
            heindex_next = g.heidtoindex[g.he[heindex_prev].next_fusion_heid];
            vidi = g.he[heindex_next].vin;
            vidj = g.he[heindex_prev].vout;
        }
    }
    else if (g.he[heindex0].prev_fusion_heid != -1)
    {
        heindex_next = heindex0;
        heindex_prev = g.heidtoindex[g.he[heindex_next].prev_fusion_heid];
        vidi = g.he[heindex_next].vin;
        vidj = g.he[heindex_prev].vout;
    }
    else if (g.he[heindex0].next_fusion_heid != -1)
    {
        heindex_prev = heindex0;
        heindex_next = g.heidtoindex[g.he[heindex_prev].next_fusion_heid];
        vidi = g.he[heindex_next].vin;
        vidj = g.he[heindex_prev].vout;
    }
    // A dangling dimer's free end (a vertex with a single dimer) has that
    // dimer's own two halfedges on either side of its boundary gap, which the
    // boundary relinking below does not handle (it left broken links that
    // made update_boundary exit). Such ends are removed by
    // attempt_remove_merge_dimer instead.
    if (vertex_degree(g, vidi) < 2 || vertex_degree(g, vidj) < 2)
        return -1;
    heid_next = g.he[heindex_next].id;
    heid_prev = g.he[heindex_prev].id;

    //double check if it is not wedge
    if (g.he[heindex_next].nextid_boundary == g.he[heindex_prev].previd_boundary)
    {
        std::cout << "error in fusion, this is a wedge!! " << endl;
        std::exit(-1);
    }
    // now save the status

    /* save the other side to update boundary index  heidbegin and heidend are begin and end of the loop for rupdating the bound_index*/
    int heidbegin = g.he[heindex_prev].nextid_boundary;
    int heidend = g.he[heindex_next].previd_boundary;

    if (heidbegin == -1 || heidend == -1)
    {
        std::cout << "error in fusion wrong heidbegin heidend" << endl;
        std::exit(-1);
    }
    //std::cout << "00 in fusion heidend " <<heidend<<endl;
    //std::cout << "00 in fusion heidbegin " <<heidbegin<<endl;

    double e1 = 0;
    e1 += g.compute_energy();
    //e1 += g.vertex_energy(vidi);
    //e1 += g.vertex_energy(vidj);
    //std::cout << " e1 is " << e1 << endl;

    //double e1test=0;

    //save vecupdate old neighbors except vidi , vidj
    int vindexi = g.vidtoindex[vidi];
    int vindexj = g.vidtoindex[vidj];

    vector<int> vecupdate;
    for (vector<int>::iterator it = g.v[vindexj].vneigh.begin(); it != g.v[vindexj].vneigh.end(); ++it)
    {
        if (*it != vidi)
            vecupdate.push_back(*it);
    }

    for (vector<int>::iterator it = g.v[vindexi].vneigh.begin(); it != g.v[vindexi].vneigh.end(); ++it)
    {
        if (*it != vidj)
            vecupdate.push_back(*it);
    }

    //save old vertex i
    VTX *vtxi;
    vtxi = new VTX;
    g.save_vtx(vidi, vtxi);

    //save old vertex j
    VTX *vtxj;
    vtxj = new VTX;
    g.save_vtx(vidj, vtxj);

    double *tempv = new double[3];
    double *newv = new double[3];
    centvec(g.v[vindexi].co, g.v[vindexj].co, newv); //tempv if random
    //no random position
    //g.move_p(tempv, newv, r);

    //add_new vertex  vid is newvid
    g.add_vertex(newv);
    int newvid = g.Nvlast - 1;
    //update index
//    std::cout << "updating index after add vertex (l 4234)" << std::endl;
    g.update_index(); // work ids after this
    //std::cout << " newvid is " << newvid << " vidtoindex[newvid] is " << g.vidtoindex[newvid] << " Nv is " << g.Nv << endl;
    delete[] tempv;
    delete[] newv;

    //std::cout << "new vertex added" << endl;

    //merging vertices
    //std::cout<< " After addition g.Nv " << g.Nv <<endl;
    int newvindex = g.vidtoindex[newvid];
    vindexi = g.vidtoindex[vidi];
    vindexj = g.vidtoindex[vidj];
    for (vector<int>::iterator ithe = g.v[vindexi].hein.begin(); ithe != g.v[vindexi].hein.end(); ++ithe)
    {

        g.v[newvindex].hein.push_back(*ithe);
        int heindex0 = g.heidtoindex[*ithe];
        g.he[heindex0].vout = newvid;
        g.he[g.heidtoindex[g.he[heindex0].opid]].vin = newvid;
        g.update_half_edge(g.he[heindex0].id);
        g.update_half_edge(g.he[heindex0].opid);
    }

    for (vector<int>::iterator ithe = g.v[vindexj].hein.begin(); ithe != g.v[vindexj].hein.end(); ++ithe)
    {

        g.v[newvindex].hein.push_back(*ithe);
        int heindex0 = g.heidtoindex[*ithe];
        g.he[heindex0].vout = newvid;
        g.he[g.heidtoindex[g.he[heindex0].opid]].vin = newvid;
        g.update_half_edge(g.he[heindex0].id);
        g.update_half_edge(g.he[heindex0].opid);
    }

    if (vindexi > vindexj)
    {
        g.delete_vertex(vidi);
        g.delete_vertex(vidj);
    }
    else
    {
        g.delete_vertex(vidj);
        g.delete_vertex(vidi);
    }

    //std::cout<< " After delete g.Nv " << g.Nv <<endl;
//    std::cout << "updating index after delete vertex (l 4281)" << std::endl;
    g.update_index();

    //can do only for those not connected
    g.he[g.heidtoindex[heid_next]].previd = heid_prev;
    g.he[g.heidtoindex[heid_prev]].nextid = heid_next;
    g.set_prev_next_boundary(heid_prev, heid_next);
    //g.set_prev_next(hei_, heidprev, heidnext);
    //g.set_prev_next(heidprev, heidnext, heidm);
    //g.set_prev_next(heidnext, heidm, heidprev);
    //std::cout << "in fusion next prev is set " << endl;

    g.update_boundary();
    g.update_normals();
    g.update_excluder_top_vertex(g.vidtoindex[newvid]);

    double e2 = g.find_dg(g.he[g.heidtoindex[heid_prev]].type, g.he[g.heidtoindex[heid_next]].type, g.he[heindex_next].din);

    //std::cout << " e2 bind is " << e2 << endl;
    //std::cout << " now new structure " << endl;
    //int overlap = -1;

    if (g.Test_assembly == 1)
    {
        //double e2test=g.compute_energy();
        //std::cout << "de test total is " << e2test-e1test<<endl;

        int vid0 = newvid;
        int vindex0 = g.vidtoindex[vid0];
        double v_eng = 0;
        for (vector<int>::iterator ithe = g.v[vindex0].hein.begin(); ithe != g.v[vindex0].hein.end(); ++ithe)
        {
            int heindex = g.heidtoindex[*ithe];
            std::cout << " hein is " << *ithe << " stretch_energy is " << g.stretch_energy(heindex) << " bend_energy is" << g.bend_energy(heindex) << " dimer_bend is " << g.dimer_bend_energy(heindex) << endl;
            v_eng += g.stretch_energy(heindex);
            v_eng += g.bend_energy(heindex);
            v_eng += g.dimer_bend_energy(heindex);

            if (g.he[heindex].previd != -1)
            {

                int previndex = g.heidtoindex[g.he[heindex].previd];
                v_eng += g.dimer_bend_energy(previndex);
                std::cout << "adding other side previd is " << g.he[heindex].previd << " dimer_bend is " << g.dimer_bend_energy(previndex) << endl;
                //if (is_boundary(he[heindex].previd)<0) {
                v_eng += g.bend_energy(previndex);
                //}
            }
            if (g.he[heindex].nextid != -1)
            {

                int nextindex = g.heidtoindex[g.he[heindex].nextid];
                std::cout << "adding other side nextid is" << g.he[heindex].nextid << " dimer_bend is " << g.dimer_bend_energy(nextindex) << endl;
                v_eng += g.dimer_bend_energy(nextindex);
            }
        }
        std::cout << "total is " << v_eng << endl;
    }
    e2 += g.compute_energy();

    //std::cout << " e2 is " << e2 << endl;
    //final configuration  // binding energies!

    //double vp = 1; //4 / 3. * 4 * M_PI * g.xi * g.xi * g.xi;
    double vp = g.l_thermal_kappa * g.l_thermal_kappa * g.l_thermal_kappa;
    double de = e2 - e1;
    //std::cout <<"de is " <<de <<endl;
    double crit = exp(-de / g.T) * 2 / (vp); //double check
    if (g.Test_assembly == 1)
    {
        std::cout << "crit is " << crit << endl;
        crit = 1;
    }
    //std::cout << "crit is "<<crit <<endl;
    //std::cout << " for now neglecting overlap " <<endl;
    int overlapflag = -1;
    //
    /* update neighbors of "neighbors of vtxi and vtxj"  */
    for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
    {
        g.update_neigh_vertex(*it);
    }

    g.update_neigh_vertex(newvid);
    int newvindex0 = g.vidtoindex[newvid];
    if (g.v[newvindex0].vneigh.size() > 0)
    {
        for (vector<int>::iterator it = g.v[newvindex0].vneigh.begin(); it != g.v[newvindex0].vneigh.end(); ++it)
        {
            g.update_neigh_vertex(*it);
            //vecupdate.push_back(*it);
        }
    }

    if (g.check_overlap_g(newvid) < 0)
    {
        overlapflag = 1;
    }
    else
    {
        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
        {

            if (g.check_overlap_g(*it) < 0)
            {
                overlapflag = 1;
            }
        }
    }
    if (gsl_rng_uniform(rg) < crit && overlapflag == -1)
    {

        //std::cout << "00 in fusion fusion crit is met"<<endl;
        //std::cout << "00 in fusion g.Nboundary "<< g.Nboundary << " g.Nboundarylast " << g.Nboundarylast<< endl;
        //g.check_odd_neigh();
        g.v[newvindex0].doubleboundary = 1;

        /* update the boundary */ //already set
        //g.set_prev_next_boundary(heid_prev,heid_next);

        /* other side , change the boundary index */

        //std::cout << "00 in fusion other side , add Nboundary , change the boundary index "<<endl;

        g.set_prev_next_boundary(heidend, heidbegin);

        int checkendheid = heidbegin;
        int bi = g.Nboundarylast;
        while (checkendheid != heidend)
        {

            //std::cout << "00 in fusion updating boundary index for heid checkendheid= "<< checkendheid << endl;
            //std::cout << "00 before update boundary_index is "<< g.he[g.heidtoindex[checkendheid]].boundary_index <<endl;
            g.he[g.heidtoindex[checkendheid]].boundary_index = bi;
            //std::cout << "00 after update boundary_index is "<< g.he[g.heidtoindex[checkendheid]].boundary_index <<endl;
            checkendheid = g.he[g.heidtoindex[checkendheid]].nextid_boundary;
            if (checkendheid == -1)
            {
                std::cout << "00 error in fusion updating boundary index " << endl;
                std::exit(-1);
            }
        }
        g.he[g.heidtoindex[heidend]].boundary_index = bi;

        g.Nboundary++;
        g.Nboundarylast++;
        //std::cout << "00 in fusion g.Nboundary "<< g.Nboundary << " g.Nboundarylast " << g.Nboundarylast<< endl;
        //temp test
        checkendheid = heid_next;
        while (checkendheid != heid_prev)
        {

            //std::cout << "00 in fusion other side heid checkendheid= "<< checkendheid << endl;
            //std::cout << "00 other side g.he[g.heidtoindex[checkendheid]].boundary_index is "<< g.he[g.heidtoindex[checkendheid]].boundary_index <<endl;
            checkendheid = g.he[g.heidtoindex[checkendheid]].nextid_boundary;
            if (checkendheid == -1)
            {
                std::cout << "00 error in other side boundary index " << endl;
                std::exit(-1);
            }
        }
        // remove it after test

        vecupdate.clear();
        delete vtxi;
        delete vtxj;
        return 1;
    }
    else
    {
        //std::cout << "fusion not accepted  now move things back to what it was " << endl; //

        g.he[g.heidtoindex[heid_prev]].nextid = -1;
        g.he[g.heidtoindex[heid_next]].previd = -1;

        g.set_prev_next_boundary(heid_prev, heidbegin);
        g.set_prev_next_boundary(heidend, heid_next);

        //std::cout << "fusion not accepted deleting  newvid "<< newvid << endl;
        //vector<int> vecupdate;
        int vindextemp = g.vidtoindex[newvid];
        //std::cout << "newvid  vindex is "<< vindextemp << endl;
        //std::cout << " now delete its neighbors " << endl;
        if (g.v[vindextemp].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindextemp].vneigh.begin(); it != g.v[vindextemp].vneigh.end(); ++it)
            {
                vecupdate.push_back(*it);
            }
        }

        //std::cout << "g.Nv " << g.Nv <<endl;
        //std::cout << "fusion not accepted adding vtxi back" << endl;
        g.add_vertex(vtxi->co);

        int lastindex = g.vidtoindex[g.Nvlast - 1];
        for (vector<int>::iterator ithe = vtxi->hein.begin(); ithe != vtxi->hein.end(); ++ithe)
        {

            int heindex = g.heidtoindex[*ithe];
            g.v[lastindex].hein.push_back(*ithe);
            g.he[heindex].vout = g.v[lastindex].vid;
            g.he[g.heidtoindex[g.he[heindex].opid]].vin = g.v[lastindex].vid;
            g.update_half_edge(g.he[heindex].id);
            g.update_half_edge(g.he[heindex].opid);
        }
        //std::cout << "g.Nv " << g.Nv <<endl;
        //std::cout << "fusion not accepted adding vtxj back" << endl;
        g.add_vertex(vtxj->co);

        lastindex = g.vidtoindex[g.Nvlast - 1];
        for (vector<int>::iterator ithe = vtxj->hein.begin(); ithe != vtxj->hein.end(); ++ithe)
        {
            int heindex = g.heidtoindex[*ithe];
            g.v[lastindex].hein.push_back(*ithe);
            ////std::cout << "updating vout of he " << g.he[heindex].id << "index " << heindex << " *ithe " << *ithe <<endl;
            g.he[heindex].vout = g.v[lastindex].vid;
            g.he[g.heidtoindex[g.he[heindex].opid]].vin = g.v[lastindex].vid;
            g.update_half_edge(g.he[heindex].id);
            g.update_half_edge(g.he[heindex].opid);
        }

        //std::cout <<" deleting ne vertex" <<endl;
        g.delete_vertex(newvid);

        //std::cout <<" deleted , updating index" <<endl;
        //g.update_index();
        //std::cout << "g.Nv " << g.Nv <<endl;
        // std::cout << "fusion not accepted updating index here !!!!!!!!!!!! "<< endl;
//        std::cout << "updating index after delete vertex (l 4510)" << std::endl;
        g.update_index();

        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
        {

            //std::cout <<" *it"<< *it <<endl;
            if (*it != newvid)
            {
                g.update_neigh_vertex(*it);
            }
        }
        g.update_neigh_vertex(g.Nvlast - 1);
        int vindex0 = g.vidtoindex[g.Nvlast - 1];
        if (g.v[vindex0].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
            {
                g.update_neigh_vertex(*it);
            }
        }
        g.update_neigh_vertex(g.Nvlast - 2);
        vindex0 = g.vidtoindex[g.Nvlast - 2];
        if (g.v[vindex0].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
            {
                g.update_neigh_vertex(*it);
            }
        }
        //std::cout<<"attempt_vertex_fusion not accepted" <<endl;
        //g.check_odd_neigh();
        delete vtxi;
        delete vtxj;
        vecupdate.clear();
        return 0;
    }
    return -1;
}

/*****************Fission *********************/
/* Nboundary should be>1 for this to happen */

int MC::attempt_fission(System &g)
{
    //std::cout << "in attempt Fission  " << endl;
    if (g.Nboundary < 2)
        return -1;


    int ind = gsl_rng_uniform_int(rg, g.boundary.size()); //choose a boundary halfedge
    int heid0 = g.boundary[ind];
    int heindex0 = g.heidtoindex[heid0];
    int vid0 = -1;
    int heid_prev = -1;
    int heid_next = -1;

    //randomly choose vin or vout vertex for opening
    //choose previuos and next heid
    if (g.v[g.vidtoindex[g.he[heindex0].vin]].doubleboundary != -1)
    {
        vid0 = g.he[heindex0].vin;
        heid_prev = g.he[heindex0].previd;
        heid_next = heid0;
    }
    else if (g.v[g.vidtoindex[g.he[heindex0].vout]].doubleboundary != -1)
    {
        vid0 = g.he[heindex0].vout;
        heid_prev = heid0;
        heid_next = g.he[heindex0].nextid;
    }

    else
    {
        return -1;
    }

    if (heid_prev == -1 || heid_next == -1)
    {
        return -1;
    } // vertex should be bound

    {
        // vid0 is a "doubleboundary" vertex where 2 boundary loops meet.
        // The vertex-splitting surgery below assumes both loops are normal,
        // well-connected shell fragments -- not true if one of them is an
        // isolated pendant trimer's own loop (attempt_add_trimer_dimer),
        // whose "other half" is just 2 leaf vertices. Reject rather than
        // corrupt the boundary chain (nothing mutated yet).
        int vindex0check = g.vidtoindex[vid0];
        if (is_pendant_boundary_loop(g, g.v[vindex0check].heboundaryoutid) ||
            is_pendant_boundary_loop(g, g.v[vindex0check].heboundaryoutid2))
        {
            return -1;
        }
    }

    if (g.he[g.heidtoindex[heid_prev]].boundary_index != g.he[g.heidtoindex[heid_next]].boundary_index)
    {
        // Nothing has been mutated yet, so it's safe to just reject this
        // candidate instead of crashing the whole run.
        return -1;
    }

    // vertex should be double boundary
    // if  other side is also bound return -1; ?

    //save the vertex
    vector<int> vecupdate;
    int vindex0 = g.vidtoindex[vid0];
    for (vector<int>::iterator it = g.v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
    {
        vecupdate.push_back(*it);
    }

    double e1 = 0;
    //energy of initial configuration
    e1 += g.vertex_energy(vid0);
    e1 += g.find_dg(g.he[g.heidtoindex[heid_prev]].type, g.he[g.heidtoindex[heid_next]].type, g.he[g.heidtoindex[heid_next]].din);

    //ToDo make it through function
    //now do the unbind_fission
    //break the bond
    g.he[g.heidtoindex[heid_prev]].nextid = -1;
    g.he[g.heidtoindex[heid_next]].previd = -1;



    //Find new next previuos boundary
    /*int nextid_boundary = -1;
    int newprevid_boundary = -1;
    
    for (vector<int>::iterator it = g.v[vindex0].hein.begin(); it != g.v[vindex0].hein.end(); ++it)
    {
        if (*it != heid_prev && g.is_boundary(*it) > 0)
            newprevid_boundary = *it;
        if (*it != heid_next && g.is_boundary(g.he[g.heidtoindex[*it]].opid) > 0)
            newnextid_boundary = *it;
    }*/

    /*temp test */
    int nextidboundary0 = -1;
    int previdboundary0 = -1;
    if (g.v[g.vidtoindex[vid0]].heboundaryoutid == heid_next)
    {
        nextidboundary0 = g.v[g.vidtoindex[vid0]].heboundaryoutid2;
        previdboundary0 = g.he[g.heidtoindex[nextidboundary0]].previd_boundary;
    }
    else if (g.v[g.vidtoindex[vid0]].heboundaryoutid2 == heid_next)
    {
        nextidboundary0 = g.v[g.vidtoindex[vid0]].heboundaryoutid;
        previdboundary0 = g.he[g.heidtoindex[nextidboundary0]].previd_boundary;
    }
    else
    {
        std::cout << "error in fission heboundaryoutid" << endl;
    }

    if (nextidboundary0 == -1 || previdboundary0 == -1)
    {
        // Undo the bond break above (nothing else has been mutated yet)
        // and reject this candidate instead of crashing the whole run.
        g.he[g.heidtoindex[heid_prev]].nextid = heid_next;
        g.he[g.heidtoindex[heid_next]].previd = heid_prev;
        return -1;
    }

    int newvid_prev = -1;
    int newvid_next = -1;

    double *newv1 = new double[3];
    double *newv2 = new double[3];
    double *tempv = new double[3];
    g.move_p( g.v[vindex0].co, tempv, rg); // move one in one direction //
    multvec(tempv, .5, newv1);

    // move the other one in opposit direction
    subvec(newv1, g.v[vindex0].co, tempv);
    addvec(g.v[vindex0].co, tempv, newv2);

    //int xidnextopindex = g.heidtoindex[g.he[g.heidtoindex[xidopid]].nextid];
    double len_prev_1 = veclen(g.he[g.heidtoindex[heid_prev]].hecent, newv1);
    double len_prev_2 = veclen(g.he[g.heidtoindex[heid_prev]].hecent, newv2);

    //std::cout << "len1 is "<< len1 << " len2 is " << len2 <<endl;

    /* store old vtx */
    VTX *vtxi;
    vtxi = new VTX;
    g.save_vtx(vid0, vtxi);

    //std::cout << "vtxi updated hein vtxi->hein.size()" <<vtxi->hein.size() <<endl;

    g.add_vertex(newv1);
    g.add_vertex(newv2);

    //std::cout << "in fission Nv is " << g.Nv << " Nvlast is " << g.Nvlast <<endl;
    if (len_prev_1 <= len_prev_2)
    {
        newvid_prev = g.Nvlast - 2; // first added vertex
        newvid_next = g.Nvlast - 1; // later added vertex
    }
    else
    {
        newvid_prev = g.Nvlast - 1; // later added vertex
        newvid_next = g.Nvlast - 2; // first added vertex
    }

    delete[] newv1;
    delete[] newv2;
    delete[] tempv;

    // now transfer edges of the heid_prev side
    //std::cout << endl;
    //std::cout << "in fission now transfer edges of the heid_prev side" <<endl;
    int yid = heid_prev;
    int yidopid = g.he[g.heidtoindex[yid]].opid;
    // The loop below recomputes this exact yidopid on its first pass (line
    // "yidopid = g.he[g.heidtoindex[yid]].opid" just inside the loop, same
    // yid) and already treats is_boundary(yidopid)>0 as its own normal
    // single-iteration exit condition (see the break a few lines down) --
    // so this was a redundant duplicate check that just hard-exited
    // instead of letting the loop handle it the same way it handles every
    // other iteration. Removed rather than worked around: there's nothing
    // here to reject or roll back, the loop already does the right thing.
    while (true)
    {
        //std::cout << "updating vout of yid " << yid << " to " << newvid_prev << endl;
        //std::cout << "in fission boundary index:  g.he[g.heidtoindex[yid]].boundaryindex " << g.he[g.heidtoindex[yid]].boundary_index<<endl;
        //std::cout << "in fission boundary index:  g.he[g.heidtoindex[yidopid]].boundaryindex " << g.he[g.heidtoindex[yidopid]].boundary_index<<endl;
        g.v[g.vidtoindex[newvid_prev]].hein.push_back(yid);
        //std::cout << "cleared vidtoindex" << std::endl;
        yidopid = g.he[g.heidtoindex[yid]].opid;
        //std::cout << "cleared heidtoindex" << std::endl;
        g.he[g.heidtoindex[yid]].vout = newvid_prev;
        g.he[g.heidtoindex[yidopid]].vin = newvid_prev;
        g.update_half_edge(yid);
        g.update_half_edge(yidopid);
        if (g.is_boundary(yidopid) > 0)
        { //std::cout << "yid  shoul be -1" << yid <<endl;
            break;
        }
        yid = g.he[g.heidtoindex[yidopid]].previd;
    }
    //std::cout << endl;
    //now transfer edges of the heid_next side
    //std::cout << "in fission now transfer edges of the heid_next side" <<endl;

    int zid = heid_next;
    int zidopid = -1; //g.he[g.heidtoindex[yid]].opid;
    while (true)
    {

        zidopid = g.he[g.heidtoindex[zid]].opid;
        //std::cout << "updating vout of zidopid " << zidopid << " to " << newvid_next << endl;
        //std::cout << "in fission boundary index:  g.he[g.heidtoindex[zid]].boundaryindex " << g.he[g.heidtoindex[zid]].boundary_index<<endl;
        //std::cout << "in fission boundary index:  g.he[g.heidtoindex[zidopid]].boundaryindex " << g.he[g.heidtoindex[zidopid]].boundary_index<<endl;
        g.v[g.vidtoindex[newvid_next]].hein.push_back(zidopid);
        //std::cout << "cleared vidtoindex" << std::endl;

        g.he[g.heidtoindex[zid]].vin = newvid_next;
        //std::cout << "cleared heidtoindex" << std::endl;
        g.he[g.heidtoindex[zidopid]].vout = newvid_next;
        g.update_half_edge(zid);
        g.update_half_edge(zidopid);

        zid = g.he[g.heidtoindex[zidopid]].nextid;
        if (zid == -1)
        { //std::cout << "zid  is -1" << zid <<endl;
            break;
        }
    }

    //std::cout << "in fission now delete the vertex" <<endl;

    g.delete_vertex(vid0);
    //std::cout << "done" << std::endl;
    //std::cout << "in fission now update boundary" <<endl;
    //g.update_boundary(); should not update the boundary before
    // calculate energy

    //std::cout << "in fission now update index " <<endl;
    ////std::cout << "in fission test vid outs "<<endl;
    /*
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
    	std::cout << "heid " << it->id << " it->vout " << it->vout <<endl;

     }
    */

//    std::cout << "updating index in wedge fission (l 4774)" << std::endl;
    g.update_index();

    //std::cout << "done updating index" << std::endl;
    //std::cout << "in fission now update normals " <<endl;
    g.update_normals();

    double e2 = 0;
    //energy of final
    //std::cout << "in fission now calculate energy" <<endl;
    e2 += g.vertex_energy(newvid_next);
    //std::cout << "in fission now calculate energy" <<endl;
    e2 += g.vertex_energy(newvid_prev);

    //double vp = 1; //4 / 3. * 4 * M_PI * g.xi * g.xi * g.xi;
    double vp = g.l_thermal_kappa * g.l_thermal_kappa * g.l_thermal_kappa;
    double de = e2 - e1;
    double crit = exp(-de / g.T) * (vp * 2);
    //if (g.Test_assembly==1) { crit=1;}

    int overlapflag = -1;
    //std::cout << "in fission now update index" <<endl;
//    std::cout << "updating index in wedge fission (l 4796)" << std::endl;
    g.update_index();

    // update old neighbors
    //std::cout << "in fission now add neighbors" <<endl;

    /*if vecupdate.size()for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
    {
        
        if (*it != vid0)
            g.update_neigh_vertex(*it);
    }*/

    //update new and neighbors
    //std::cout << "in fission update new and neighbors" <<endl;
    g.update_neigh_vertex_and_neigh(newvid_next);
    g.update_neigh_vertex_and_neigh(newvid_prev);

    if (g.check_overlap_g(newvid_prev) < 0)
    {
        overlapflag = 1;
    }
    else if (g.check_overlap_g(newvid_next) < 0)
    {
        overlapflag = 1;
    }
    else
    {
        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
        {

            if (g.check_overlap_g(*it) < 0)
            {
                overlapflag = 1;
            }
        }
    }

    // never leave a vertex with a single dimer (rejected like an overlap)
    if (vertex_degree(g, newvid_prev) < 2 || vertex_degree(g, newvid_next) < 2)
        overlapflag = 1;
    if ((gsl_rng_uniform(rg) < crit && overlapflag == -1) || g.Test_assembly == 1)
    {
        //std::cout << "fission accepted added vid " << newvid_prev << " " << newvid_next << endl;
        //std::cout << "fission accepted opeened heid_prev" << heid_prev << " and heid_next" << heid_next << endl;

        //std::cout << "#############" << endl;
        /* read the boundary index from one side */
        /* find other side begin */
        /* start a loop from that begin */
        /* until arrive at the new vertex */
        /* update the boundary index array */

        int nb = g.he[g.heidtoindex[heid_prev]].boundary_index;
        int heidupdate = nextidboundary0;

        while (heidupdate != previdboundary0)
        {
            g.he[g.heidtoindex[heidupdate]].boundary_index = nb;
            heidupdate = g.he[g.heidtoindex[heidupdate]].nextid_boundary;
        }
        g.he[g.heidtoindex[heidupdate]].boundary_index = nb;

        //set boundary next previous
        //std::cout << "in fission update boundary heid_prev" << heid_prev << " and , nextidboundary0 " << nextidboundary0<<endl;

        g.set_prev_next_boundary(heid_prev, nextidboundary0);
        //std::cout << "in fission update boundary previdboundary0" << previdboundary0 << " and heid_next " << heid_next <<endl;
        g.set_prev_next_boundary(previdboundary0, heid_next);
        g.Nboundary--;

        delete vtxi;
        //g.check_odd_neigh();
        return 1;
    }
    else
    {
        //std::cout << "in fission not acepted " << endl;
        //vector<int> vecupdate;
        int vindextemp = g.vidtoindex[g.Nvlast - 1];
        if (g.v[vindextemp].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindextemp].vneigh.begin(); it != g.v[vindextemp].vneigh.end(); ++it)
            {
                vecupdate.push_back(*it);
            }
        }
        vindextemp = g.vidtoindex[g.Nvlast - 2];
        if (g.v[vindextemp].vneigh.size() > 0)
        {
            for (vector<int>::iterator it = g.v[vindextemp].vneigh.begin(); it != g.v[vindextemp].vneigh.end(); ++it)
            {
                vecupdate.push_back(*it);
            }
        }
        //std::cout << "fission not accepted " << endl; // now move things back to what it was

        g.add_vertex(vtxi->co);
        //update added neighbors

        //std::cout << "vtxi is added back -- updating indices g.Nvlast " << g.Nvlast  << " g.Nv "<< g.Nv <<endl;

        int lastindex = g.vidtoindex[g.Nvlast - 1];

        for (vector<int>::iterator ithe = vtxi->hein.begin(); ithe != vtxi->hein.end(); ++ithe)
        {
            g.v[lastindex].hein.push_back(*ithe);
            int heindex = g.heidtoindex[*ithe];
            g.he[heindex].vout = g.v[lastindex].vid;
            g.he[g.heidtoindex[g.he[heindex].opid]].vin = g.v[lastindex].vid;

            g.update_half_edge(g.he[heindex].id);
            g.update_half_edge(g.he[heindex].opid);
            //std::cout << " heid is " << g.he[heindex].id <<endl;
            //std::cout << " heid opid is " << g.he[heindex].opid <<endl;
        }

        g.he[g.heidtoindex[heid_prev]].nextid = heid_next;
        g.he[g.heidtoindex[heid_next]].previd = heid_prev;
        //g.set_prev_next(xid, xidprevid, xidnextid);
        //g.set_prev_next(xidprevid, xidnextid, xid);
        //g.set_prev_next(xidnextid, xid, xidprevid);

        int newvindex1 = g.vidtoindex[newvid_next];
        int newvindex2 = g.vidtoindex[newvid_prev];
        //std::cout << " try deleting BEFORE!!!!! putting back the xtzi" <<endl;
        if (newvindex1 > newvindex2)
        {
            g.delete_vertex(g.v[newvindex1].vid);
            g.delete_vertex(g.v[newvindex2].vid);
        }
        else
        {
            g.delete_vertex(g.v[newvindex2].vid);
            g.delete_vertex(g.v[newvindex1].vid);
        }
        ///std::cout <<"no fission updating neighbor list"<<endl;
        //UPDATE INDICES

        //std::cout << "0000 fission" <<endl;
//        std::cout << "updating index in fission rejection (l 4932)..." << std::endl;
        g.update_index();
        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
        {

            //std::cout <<" *it"<< *it <<endl;
            if ((*it != newvid_next) && (*it != newvid_prev))
            {
                g.update_neigh_vertex(*it);
            }
        }

        //std::cout << "2222 fission" <<endl;

        g.update_neigh_vertex_and_neigh(g.Nvlast - 1);

        //std::cout << "done updating index and neigh vertices" << std::endl;


        /*
            g.check_odd_neigh();
            
            for (unsigned int i = 0; i < g.v.size(); i++)
            {    
                if (g.check_overlap_g(g.v[i].vid) < 0) { 
                    
                    dump_lammps_data_file(g, 5555555);
                    std::cout << "after move vertex" <<endl;
                    std::cout <<"OVERLAP vid " << g.v[i].vid << "vindex is " << g.vidtoindex[g.v[i].vid] << endl;
                    //g.find_overlap_g(g.v[ind].vid);
                    std::exit(-1); 
                } 
            } */
        vecupdate.clear();
        delete vtxi;

        //Check that vouts are in vertex id list
        for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        {
            //std::cout << "it->vout: " << it->vout << std::endl;
            int vout_in_v = 0;
            for (vector<VTX>::iterator it2 = g.v.begin(); it2 != g.v.end(); ++it2){
                //std::cout << "it2->vid: " << it2->vid << std::endl;
                if(it->vout==it2->vid) vout_in_v = 1;
            }
            if (vout_in_v==0){
                std::cout << "WARNING: in fission rejection: vout (" << it->vout << ") is not in the vextex id list!" << std::endl;
            }
        }


        return 0;
    }

    return -1;
}

/************************** unbind wedge **************************/
/******************************************************************/

int MC::attempt_unbind_wedge_dimer(System &g, int heid0)
{
    ////std::cout << "in attempt unbind_wedge "<< endl;

    int heindex0 = g.heidtoindex[heid0];   // this edge can bcome next or prev
    int heid_next = g.he[heindex0].nextid; // next bound on boundary
    int heid_prev = g.he[heindex0].previd; // prev bound on boundary
    //std::cout << "heid0 "<< heid0 << " heindex0 " << heindex0 << " heid_next_surf " << g.he[heindex0].nextid_boundary << " heid_prev_surf  " << g.he[heindex0].previd_boundary <<endl;
    //std::cout << "in unbind wedge heid0 "<< heid0 << " heindex0 " << heindex0 << " heid_next " << g.he[heindex0].nextid << " heid_prev " << g.he[heindex0].previd <<endl;

    if ((heid_next != -1) && (heid_prev != -1))
    {
        std::cout << heid0 << " heindex0 " << heindex0 << " heid_next_surf " << g.he[heindex0].nextid_boundary << " heid_prev_surf  " << g.he[heindex0].previd_boundary << endl;
        std::cout << " both next and previus on boundary !  wrong geometry!?" << endl;
        std::exit(-1);
    }

    int previndex = -1;
    //g.heidtoindex[heid_prev];
    int nextindex = -1;
    //g.heidtoindex[heid_next];

    if (heid_next != -1)
    {
        //std::cout << " unbind this and next" <<endl;
        nextindex = g.heidtoindex[heid_next];

        previndex = heindex0;
    }
    else if (heid_prev != -1)
    {
        //std::cout << " unbind this and prev" <<endl;
        previndex = g.heidtoindex[heid_prev];

        nextindex = heindex0;
    }
    else
    {
        std::cout << " no next no previus why in unbind!?" << endl;
        std::exit(-1);
    }
    int vid0 = g.he[nextindex].vin;
    /* if it is double boundary, other side should be bonded */
    if (g.v[g.vidtoindex[vid0]].doubleboundary == 1)
    {
        if (g.he[nextindex].id == g.v[g.vidtoindex[vid0]].heboundaryoutid)
        {
            if (g.he[g.heidtoindex[g.v[g.vidtoindex[vid0]].heboundaryoutid2]].previd == -1)
            {
                return (-1);
            }
        }
        else if (g.he[nextindex].id == g.v[g.vidtoindex[vid0]].heboundaryoutid2)
        {
            if (g.he[g.heidtoindex[g.v[g.vidtoindex[vid0]].heboundaryoutid]].previd == -1)
            {
                return (-1);
            }
        }
    }

    //std::cout << heid0 << heid0 << " nextindex " << nextindex << " nextid " << g.he[nextindex].id << " previndex " << previndex << " previd " << g.he[previndex].id <<endl;

    //now next and prev are obvoius
    double de = -g.find_dg(g.he[previndex].type, g.he[nextindex].type, g.he[nextindex].din);
    de -= g.dimer_bend_energy(previndex); //+g.bend_energy(nextindex)+g.bend_energy(previndex);
    double crit = exp((-de) / g.T);

    if (g.Test_assembly == 1)
    {
        std::cout << " unbind wedge de is " << de << " crit is " << crit << endl;
        crit = 1;
    }
    if (gsl_rng_uniform(rg) < crit)
    {
        g.he[previndex].nextid = -1;
        g.he[nextindex].previd = -1;
        //std::cout <<" unbind done " << g.he[previndex].id << " and " << g.he[nextindex].id <<endl;
        return 1;
    }
    //std::cout << " could not unbind crit not met" <<endl;
    return -1;
}

/* new test

int attempt_bind_wedge_dimer(System &g, int heid0, gsl_rng *r)
{
}*/

int MC::attempt_bind_wedge_dimer(System &g, int heid0)
{
    ////std::cout << "in attempt_bind_wedge_dimer heid0 " << heid0 << endl;
    int heindex0 = g.heidtoindex[heid0]; // this edge on boundary
    if ((g.he[heindex0].nextid != -1) || (g.he[heindex0].previd != -1))
    { // it should not be bound from any end
        std::cout << "why bond edge in attempt bind wedge" << endl;
        std::exit(-1);
    }

    int heidnext = -1;
    int heidprev = -1;
    int heindexnext = -1;
    int heindexprev = -1;

    //if (gsl_rng_uniform(r) <.5){
    //out << "gsl_rng_uniform(r) <.5" <<endl;
    heidnext = g.next_open_wedge(heid0); // also tests if next is not bound
    if (heidnext != -1)
    {
        if (heidnext != g.he[heindex0].nextid_boundary)
        {
            std::cout << "00 in bind wedge dimer error nextid_boundary is " << g.he[heindex0].nextid_boundary << " heidnext is " << heidnext << endl;
        }
    } //}
      //else {
    //std::cout << "gsl_rng_uniform(r) >.5" <<endl;
    heidprev = g.pre_open_wedge(heid0);
    //}

    if (heidprev != -1)
    {
        if (heidprev != g.he[heindex0].previd_boundary)
        {
            std::cout << "00 in bind wedge dimer error previd_boundary is " << g.he[heindex0].previd_boundary << " heidprev is " << heidprev << endl;
        }
    }

    if ((heidnext != -1) && (heidprev != -1))
    {
        if (gsl_rng_uniform(rg) < .5)
        {
            heindexnext = g.heidtoindex[heidnext];
            heindexprev = heindex0;
        }
        else
        {
            heindexprev = g.heidtoindex[heidprev];
            heindexnext = heindex0;
        }
    }
    else if (heidnext != -1)
    {
        heindexnext = g.heidtoindex[heidnext];
        heindexprev = heindex0;
    }
    else if (heidprev != -1)
    {
        heindexprev = g.heidtoindex[heidprev];
        heindexnext = heindex0;
    }
    else
    {

        return -1;
    }

    // double check ??
    //if (g.he[heindexprev].previd!=-1) { //std::cout<< " other end is bound in open wedge" <<endl;
    //if (g.no_bond_boundary(heidnext) < 0) { //std::cout<< " other end is bound in open wedge" <<endl;

    if (g.he[heindexnext].nextid != -1)
    {
        std::cout << " wrong geometry in bind-wedge next has next " << endl;
        std::exit(-1);
    } //
    if (g.he[heindexprev].previd != -1)
    {
        std::cout << " wrong geometry in bind-wedge prev has prev " << endl;
        std::exit(-1);
    } //
    //int heindexnext=g.heidtoindex[heidnext];
    //std::cout <<"next open wedge is  " << heidnext << endl;

    //if (g.he[heindexprev].nextid!=-1 || g.he[heindexnext].previd!=-1) { std::cout << " wrong geometry in bind-wedge " <<endl; std::exit(-1);}

    heidnext = g.he[heindexnext].id;
    heidprev = g.he[heindexprev].id;
    //std::cout << "heidprev " << heidprev <<  " heindexnext " << heindexnext << endl;
    g.he[heindexprev].nextid = g.he[heindexnext].id;
    g.he[heindexnext].previd = g.he[heindexprev].id;

    //std::cout << "heindnext"  << heidnext << " vin " << g.he[heindexnext].vin << endl;
    //std::cout << "heindprev"  << heidprev <<"vout " << g.he[heindexnext].vin << endl;
    if (g.he[heindexnext].vin != g.he[heindexnext].vin)
    {
        std::cout << " WHAT in bind wedge!" << endl;
        std::exit(-1);
    }

    //g.get_normal(heidnext);
    //g.get_normal(heidprev);

    //std::cout << "calculate de " <<endl;
    double de = g.dimer_bend_energy(heindexprev); //+ g.bend_energy(g.heidtoindex[heidnext])+g.bend_energy(g.heidtoindex[heidprev]);
    //std::cout << "1 de is "<< de<<endl;
    de += g.find_dg(g.he[heindexprev].type, g.he[heindexnext].type, g.he[heindexnext].din);
    //std::cout << "2 de is "<< de<<endl;
    double crit = exp((-de) / g.T);
    if (g.Test_assembly == 1)
    {
        crit = 1;
    }
    if (gsl_rng_uniform(rg) < crit)
    {
        //std::cout << "bound! heidpre to heid next"  << heidprev  << heidnext << endl;
        return (1);
    }
    else
    {
        //std::cout << "Did not bound! crit is " << crit <<endl;
        g.he[heindexprev].nextid = -1;
        g.he[heindexnext].previd = -1;
        //g.update_normals();
    }
    return (-1);
}

int MC::attempt_bind_triangle(System &g, int heid0) //
{
    //std::cout << "in attempt_bind_triangle heid0 " << heid0 << endl;

    int heindex0 = g.heidtoindex[heid0]; // this edge on boundary
    /* if triangle */
    int bi = g.he[heindex0].boundary_index;

    //std::cout << "in attempt_bind_triangle heindex0 " << heindex0 <<  " boundary_index " <<bi << endl;

    if (g.is_bond_in_boundary(heid0) > 0 || g.is_bond_out_boundary(heid0) > 0)
        return -1; // should be unbound
    int nextboundaryid0 = g.he[heindex0].nextid_boundary;
    int prevboundaryid0 = g.he[heindex0].previd_boundary;

    if (nextboundaryid0 == -1 || prevboundaryid0 == -1)
    {
        std::cout << "error in attempt_bind_triangle heindex0 " << endl;
        std::exit(-1);
    }

    int nextboundaryindex0 = g.heidtoindex[nextboundaryid0]; // next of heid0
    int prevboundaryindex0 = g.heidtoindex[prevboundaryid0]; // prev of heid0

    if (g.he[prevboundaryindex0].previd != g.he[heindex0].nextid_boundary)
        return -1; // should be infront of a wedge

    //bind the other two junctions of triangle
    //std::cout << "00 set_prev_next heid0 " << heid0 << " prev: g.he[heindex0].previd_boundary " <<g.he[heindex0].previd_boundary <<" next: g.he[heindex0].nextid_boundary "<<  g.he[heindex0].nextid_boundary <<endl;
    g.set_prev_next(heid0, prevboundaryid0, nextboundaryid0);
    g.set_prev_next(prevboundaryid0, nextboundaryid0, heid0);
    g.set_prev_next(nextboundaryid0, heid0, prevboundaryid0);

    std::cout << "00 id of g.he[heindex0].nextid_boundary " << g.he[heindex0].nextid_boundary << " its previd " << g.he[g.heidtoindex[g.he[heindex0].nextid_boundary]].previd << " its nextid " << g.he[g.heidtoindex[g.he[heindex0].nextid_boundary]].nextid << endl;
    //std::cout << "00 in attempt_bind_triangle boundary_index is " << bi << endl;

    g.update_boundary();

    g.update_normals_vertex(g.vidtoindex[g.he[heindex0].vout]);
    g.update_normals_vertex(g.vidtoindex[g.he[nextboundaryindex0].vout]);
    g.update_normals_vertex(g.vidtoindex[g.he[prevboundaryindex0].vout]);

    //std::cout << "00 in attempt_bind_triangle heid0 " << heid0 << endl;
    //std::cout << "00 in attempt_bind_triangle g.he[heindex0].previd_boundary " << g.he[heindex0].previd_boundary << endl;
    //std::cout << "00 in attempt_bind_triangle g.he[heindex0].previd " << g.he[heindex0].previd << endl;
    //std::cout << "00 in attempt_bind_triangle g.he[heindex0].nextid_boundary " << g.he[heindex0].nextid_boundary << endl;
    //std::cout << "00 in attempt_bind_triangle g.he[heindex0].nextid " << g.he[heindex0].nextid << endl;

    //std::cout << "calculate de " <<endl;
    double de = g.dimer_bend_energy(prevboundaryindex0) + g.dimer_bend_energy(heindex0);
    de += g.bend_energy(prevboundaryindex0) + g.bend_energy(heindex0) + g.bend_energy(nextboundaryindex0);
    //std::cout << "1 de is "<< de<<endl;
    de += g.find_dg(g.he[prevboundaryindex0].type, g.he[heindex0].type, g.he[heindex0].din);
    de += g.find_dg(g.he[heindex0].type, g.he[nextboundaryindex0].type, g.he[nextboundaryindex0].din);

    //std::cout << "2 de is "<< de<<endl;
    double crit = exp((-de) / g.T);
    if (g.Test_assembly == 1)
    {
        crit = 1;
    }
    if (gsl_rng_uniform(rg) < crit || g.Test_assembly == 1)
    {
        g.Nboundary--;
        std::cout << "bound! triangle " << heid0 << endl;
        return (1);
    }
    else
    {
        std::cout << "Did not bind triangle! crit is " << crit << endl;
        g.he[heindex0].boundary_index = bi;
        g.he[prevboundaryindex0].boundary_index = bi;
        g.he[nextboundaryindex0].boundary_index = bi;

        // set_prev_next_boundary requires its arguments to already read as
        // boundary edges (is_boundary() true), so nextid/previd must be
        // nulled out before linking them into the boundary chain.
        g.he[heindex0].nextid = -1;
        g.he[heindex0].previd = -1;
        g.he[nextboundaryindex0].previd = -1;
        g.he[prevboundaryindex0].nextid = -1;

        g.set_prev_next_boundary(g.he[prevboundaryindex0].id, g.he[heindex0].id);
        g.set_prev_next_boundary(g.he[heindex0].id, g.he[nextboundaryindex0].id);
        g.set_prev_next_boundary(g.he[nextboundaryindex0].id, g.he[prevboundaryindex0].id);
        return (-1);
    }
    return (-1);
}

int MC::attempt_unbind_triangle(System &g, int heid0)
{

    //std::cout << "in attempt_unbind_triangle heid0 " << heid0 << endl;
    int heindex0 = g.heidtoindex[heid0]; // this edge on boundary
    /* if triangle */

    if (g.is_boundary(heid0) > 0 || g.is_boundary(g.he[heindex0].opid) > 0)
        return -1; // should not be on surface
    int nextindex0 = g.heidtoindex[g.he[heindex0].nextid];
    int previndex0 = g.heidtoindex[g.he[heindex0].previd];

    if (g.is_boundary(g.he[nextindex0].opid) > 0 || g.is_boundary(g.he[previndex0].opid) > 0)
        return -1; // sound not be the last triangle

    // The 3 vertices of this triangle must not already touch an existing,
    // separate boundary loop -- opening this triangle assumes it creates an
    // isolated 3-edge hole. If it shares a vertex with another hole, the two
    // loops would need to be merged (distinct boundary_index values), which
    // this move does not handle.
    if (g.is_vboundary(g.he[heindex0].vin) > 0 || g.is_vboundary(g.he[heindex0].vout) > 0 || g.is_vboundary(g.he[previndex0].vin) > 0)
        return -1;

    //if (g.he[previndex0].previd!=g.he[heindex0].nextid_boundary) return -1; // should be infront of a wedge

    //std::cout << "calculate de " <<endl;
    double de = -g.dimer_bend_energy(previndex0) + g.dimer_bend_energy(heindex0);
    de -= g.bend_energy(previndex0) + g.bend_energy(heindex0) + g.bend_energy(nextindex0);
    //std::cout << "1 de is "<< de<<endl;
    de -= g.find_dg(g.he[previndex0].type, g.he[heindex0].type, g.he[heindex0].din);
    de -= g.find_dg(g.he[heindex0].type, g.he[nextindex0].type, g.he[nextindex0].din);

    double crit = exp((-de) / g.T) / 2;
    if (gsl_rng_uniform(rg) < crit || g.Test_assembly == 1)
    {
        int bi = g.Nboundarylast;
        g.he[heindex0].boundary_index = bi;
        g.he[previndex0].boundary_index = bi;
        g.he[nextindex0].boundary_index = bi;

        // set_prev_next_boundary requires its arguments to already read as
        // boundary edges (is_boundary() true), so nextid/previd must be
        // nulled out before linking them into the boundary chain.
        g.he[heindex0].nextid = -1;
        g.he[heindex0].previd = -1;
        g.he[nextindex0].previd = -1;
        g.he[previndex0].nextid = -1;

        g.set_prev_next_boundary(g.he[previndex0].id, g.he[heindex0].id);
        g.set_prev_next_boundary(g.he[heindex0].id, g.he[nextindex0].id);
        g.set_prev_next_boundary(g.he[nextindex0].id, g.he[previndex0].id);

        g.Nboundary++;
        g.Nboundarylast++;
        std::cout << "ubound! triangle" << heid0 << endl;
        return (1);
    }
    else
    {
        //std::cout << "Did not unbind triangle! crit is " << crit << endl;
        return (-1);
    }
    return (-1);
}

/***** Interior dimer removal / insertion ******************************/
/* A pair of mutually reverse moves that let a dimer leave or enter the
 * interior of a shell, so that a closed (or locally closed) shell can lose a
 * dimer directly -- the boundary removal moves cannot act on a closed shell,
 * and attempt_unbind_triangle releases no stretch (strain) energy.
 *
 * Closed state: edge e = a->b shared by the complete faces (e, n1, p1) and
 * (op, n2, p2), with c = n1.vout and d = n2.vout.
 * Open state: e removed, leaving an isolated 4-edge boundary loop
 * n1 (b->c), p1 (c->a), n2 (a->d), p2 (d->b) with the wedge bonds n1->p1 and
 * n2->p2 kept, and the corners at a and b unbonded.
 *
 * Proposals: removal picks a halfedge uniformly from all Nhe (either half of
 * e: 2/Nhe); insertion picks a boundary halfedge uniformly (any of the 4 loop
 * edges: 4/Nsurf), a type for a->b uniformly (1/4) and an apo/holo state
 * (1/2, via propose_new_edge_states). Each sweep attempts one of the two
 * directions with probability 1/2.
 *
 * Target ratio pi_closed/pi_open = K exp(-dF/T), with dF the change in
 * elastic energy, contact free energy, -mu and the apo/holo terms, and
 * K = 1/4 the same per-dimer constant as the existing monomer add/remove pair
 * (2 boundary edges propose a given monomer addition, each with type
 * probability 1/4, and its acceptance carries a factor 1/2; the removal is
 * proposed by 1 boundary edge). This keeps the effective chemical potential
 * of a dimer added between existing vertices the same in both pathways.
 *
 * Both directions require interior_dimer_closed_ok on the closed state, so
 * the set of allowed transitions is symmetric. */

/* Per-halfedge elastic energy terms exactly as in System::compute_energy,
 * summed over the given halfedge ids (ids no longer present are skipped). */
double MC::local_elastic_energy(System &g, const std::vector<int> &heids)
{
    double e = 0;
    for (int heid : heids)
    {
        int heindex = g.heidtoindex[heid];
        if (heindex < 0)
            continue;
        e += 0.5 * g.stretch_energy(heindex) + 0.5 * g.bend_energy(heindex) + g.dimer_bend_energy(heindex);
    }
    return e;
}

/* local_elastic_energy split into its three terms: t[0] bond stretch,
 * t[1] binding angle (dimer_bend_energy), t[2] dihedral (bend_energy). */
void MC::local_elastic_terms(System &g, const std::vector<int> &heids, double t[3])
{
    t[0] = t[1] = t[2] = 0;
    for (int heid : heids)
    {
        int heindex = g.heidtoindex[heid];
        if (heindex < 0)
            continue;
        t[0] += 0.5 * g.stretch_energy(heindex);
        t[1] += g.dimer_bend_energy(heindex);
        t[2] += 0.5 * g.bend_energy(heindex);
    }
}

/* One line of removals.dat for an accepted removal of the dimers in heids
 * (halfedge ids; each dimer counted once), called before they are deleted.
 * dE_* = after - before for each elastic term, as used in the move's df. */
void MC::log_removal(System &g, const char *move, const std::vector<int> &heids, const double before[3],
                     const double after[3], double gbb, double dg_conf, double df)
{
    if (removal_log == nullptr)
        return;
    int n = 0, nholo = 0;
    for (int heid : heids)
    {
        int heindex = g.heidtoindex[heid];
        if (heid > g.he[heindex].opid && std::find(heids.begin(), heids.end(), g.he[heindex].opid) != heids.end())
            continue; // the other half of a dimer already counted
        n++;
        if (g.he[heindex].holo)
            nholo++;
    }
    double de = (after[0] - before[0]) + (after[1] - before[1]) + (after[2] - before[2]);
    double mu = df - (de - gbb - dg_conf); // the move's chemical potential term (0 for fragments)
    fprintf(removal_log, "%d,%s,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d\n", log_sweep, move, n, nholo,
            after[0] - before[0], after[1] - before[1], after[2] - before[2], gbb, dg_conf, mu, df, g.Nhe / 2 - n);
    fflush(removal_log);
}

/* Closed-state eligibility of edge heid0 (symmetric in heid0 / its opposite). */
bool MC::interior_dimer_closed_ok(System &g, int heid0)
{
    int eindex = g.heidtoindex[heid0];
    int opid = g.he[eindex].opid;
    int opindex = g.heidtoindex[opid];
    int n1 = g.he[eindex].nextid, p1 = g.he[eindex].previd;
    int n2 = g.he[opindex].nextid, p2 = g.he[opindex].previd;
    if (n1 == -1 || p1 == -1 || n2 == -1 || p2 == -1)
        return false; // both faces must be complete
    int n1index = g.heidtoindex[n1], p1index = g.heidtoindex[p1];
    int n2index = g.heidtoindex[n2], p2index = g.heidtoindex[p2];
    if (g.he[n1index].nextid != p1 || g.he[p1index].nextid != heid0 || g.he[n2index].nextid != p2 || g.he[p2index].nextid != opid)
        return false;

    int a = g.he[eindex].vin, b = g.he[eindex].vout;
    int c = g.he[n1index].vout, d = g.he[n2index].vout;
    if (c == d || c == a || c == b || d == a || d == b)
        return false;
    // The new 4-edge loop may touch existing holes at a, b, c and d (those
    // vertices are then shared by several loops); its own links are set
    // directly, so this needs no restriction.
    // no drug bound at any of the 4 contacts made/broken
    if (g.he[eindex].din != 0 || g.he[opindex].din != 0 || g.he[n1index].din != 0 || g.he[n2index].din != 0)
        return false;
    // coordination limit used by the other addition moves (at most 6 after adding)
    if (g.v[g.vidtoindex[a]].hein.size() > 6 || g.v[g.vidtoindex[b]].hein.size() > 6)
        return false;
    if (g.check_overlap_g(a) < 0 || g.check_overlap_g(b) < 0)
        return false;
    return true;
}

int MC::attempt_remove_interior_dimer(System &g)
{
    int heid0 = g.he[gsl_rng_uniform_int(rg, g.Nhe)].id;
    if (!interior_dimer_closed_ok(g, heid0))
        return -1;

    int eindex = g.heidtoindex[heid0];
    int opid = g.he[eindex].opid;
    int opindex = g.heidtoindex[opid];
    int n1 = g.he[eindex].nextid, p1 = g.he[eindex].previd;
    int n2 = g.he[opindex].nextid, p2 = g.he[opindex].previd;
    int n1index = g.heidtoindex[n1], p1index = g.heidtoindex[p1];
    int n2index = g.heidtoindex[n2], p2index = g.heidtoindex[p2];
    int a = g.he[eindex].vin, b = g.he[eindex].vout;
    int c = g.he[n1index].vout, d = g.he[n2index].vout;

    // halfedges whose elastic terms change (see local_elastic_energy)
    std::vector<int> ring = {n1, p1, n2, p2, g.he[n1index].opid, g.he[p1index].opid, g.he[n2index].opid, g.he[p2index].opid};
    std::vector<int> all = ring;
    all.push_back(heid0);
    all.push_back(opid);

    double e_before = local_elastic_energy(g, all);
    double tb[3], ta[3];
    if (removal_log)
        local_elastic_terms(g, all, tb);
    int etype = g.he[eindex].type, optype = g.he[opindex].type;
    double gbb = g.find_dg(g.he[p1index].type, etype, g.he[eindex].din) + g.find_dg(etype, g.he[n1index].type, g.he[n1index].din);
    gbb += g.find_dg(g.he[p2index].type, optype, g.he[opindex].din) + g.find_dg(optype, g.he[n2index].type, g.he[n2index].din);
    double dg_conf = conf_free_energy(g, {heid0});

    // tentatively open both faces (e itself is excluded from the after-sum)
    g.he[n1index].previd = -1;
    g.he[p1index].nextid = -1;
    g.he[n2index].previd = -1;
    g.he[p2index].nextid = -1;
    double e_after = local_elastic_energy(g, ring);
    if (removal_log)
        local_elastic_terms(g, ring, ta);

    double df = (e_after - e_before) - gbb + g.mu[etype] - dg_conf;
    double nsurf_open = g.boundary.size() + 4; // the 4 loop edges become boundary
    double p_remove = 2.0 / g.Nhe;
    double p_insert = (4.0 / nsurf_open) * 0.25; // loop pick * type; the 1/2 state choice is the factor 2 below
    // pi_open/pi_closed = (1/K) exp(-df/T) with 1/K = 4; the reverse insertion also
    // chooses this edge's apo/holo state with probability 1/2
    double crit = 4.0 * (p_insert / p_remove) * 0.5 * exp(-df / g.T); // = Nhe/Nsurf_open * exp(-df/T)

    if (!(gsl_rng_uniform(rg) < crit))
    {
        g.he[n1index].previd = heid0;
        g.he[p1index].nextid = heid0;
        g.he[n2index].previd = opid;
        g.he[p2index].nextid = opid;
        return -1;
    }
    if (removal_log)
        log_removal(g, "interior", {heid0, opid}, tb, ta, gbb, dg_conf, df);

    int bi = fresh_boundary_index(g);
    g.he[eindex].nextid = -1;
    g.he[eindex].previd = -1;
    g.he[opindex].nextid = -1;
    g.he[opindex].previd = -1;
    if (g.delete_edge(heid0) < 0)
    {
        std::cout << "ERROR in attempt_remove_interior_dimer: could not delete edge" << std::endl;
        std::exit(-1);
    }
    g.update_index();
    for (int heid : {n1, p1, n2, p2})
        g.he[g.heidtoindex[heid]].boundary_index = bi;
    g.set_prev_next_boundary(n1, p1);
    g.set_prev_next_boundary(p1, n2);
    g.set_prev_next_boundary(n2, p2);
    g.set_prev_next_boundary(p2, n1);
    g.Nboundary++;

    for (int vid : {a, b, c, d})
    {
        int vindex = g.vidtoindex[vid];
        g.update_geometry_vertex(vindex);
        g.update_normals_vertex(vindex);
        g.update_excluder_top_vertex(vindex);
    }
    g.update_neigh_vertex(a);
    g.update_neigh_vertex(b);
    return 1;
}

int MC::attempt_add_interior_dimer(System &g)
{
    if (g.boundary.size() == 0)
        return -1;
    double nsurf_open = g.boundary.size();
    int h0 = g.boundary[gsl_rng_uniform_int(rg, g.boundary.size())];

    // the boundary loop through h0 must have exactly 4 edges
    int loop[4];
    loop[0] = h0;
    for (int i = 1; i < 4; i++)
    {
        loop[i] = g.he[g.heidtoindex[loop[i - 1]]].nextid_boundary;
        if (loop[i] == -1 || loop[i] == h0)
            return -1;
    }
    if (g.he[g.heidtoindex[loop[3]]].nextid_boundary != h0)
        return -1;

    // exactly two opposite corners bonded (the wedges at c and d)
    int i0 = -1;
    for (int i = 0; i < 2; i++)
    {
        bool w0 = g.he[g.heidtoindex[loop[i]]].nextid == loop[i + 1];
        bool u1 = g.he[g.heidtoindex[loop[i + 1]]].nextid == loop[i + 2];
        bool w2 = g.he[g.heidtoindex[loop[i + 2]]].nextid == loop[(i + 3) % 4];
        bool u3 = g.he[g.heidtoindex[loop[(i + 3) % 4]]].nextid == loop[i];
        if (w0 && w2 && !u1 && !u3)
            i0 = i;
    }
    if (i0 == -1)
        return -1;
    int n1 = loop[i0], p1 = loop[i0 + 1], n2 = loop[i0 + 2], p2 = loop[(i0 + 3) % 4];
    int n1index = g.heidtoindex[n1], p1index = g.heidtoindex[p1];
    int n2index = g.heidtoindex[n2], p2index = g.heidtoindex[p2];
    int a = g.he[p1index].vout, b = g.he[p2index].vout;
    int c = g.he[n1index].vout, d = g.he[n2index].vout;
    if (a == b || c == d)
        return -1;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        if (it->vin == a && it->vout == b)
            return -1; // a-b already bonded
    }

    std::vector<int> ring = {n1, p1, n2, p2, g.he[n1index].opid, g.he[p1index].opid, g.he[n2index].opid, g.he[p2index].opid};
    double e_before = local_elastic_energy(g, ring);
    int bi = g.he[g.heidtoindex[h0]].boundary_index;

    // insert e = a->b closing (e, n1, p1) and (op, n2, p2)
    int etype = gsl_rng_uniform_int(rg, 4);
    int heid0 = g.Nhelast;
    g.add_edge_type(a, b, etype);
    int opid = g.he[g.heidtoindex[heid0]].opid;
    double conf_factor = 1;
    double dg_conf = propose_new_edge_states(g, {heid0}, conf_factor);

    g.set_prev_next(heid0, p1, n1);
    g.set_prev_next(n1, heid0, p1);
    g.set_prev_next(p1, n1, heid0);
    g.set_prev_next(opid, p2, n2);
    g.set_prev_next(n2, opid, p2);
    g.set_prev_next(p2, n2, opid);
    g.update_half_edge(heid0);
    g.update_half_edge(opid);
    g.update_boundary();
    for (int vid : {a, b, c, d})
    {
        int vindex = g.vidtoindex[vid];
        g.update_geometry_vertex(vindex);
        g.update_normals_vertex(vindex);
        g.update_excluder_top_vertex(vindex);
    }
    g.update_neigh_vertex(a);
    g.update_neigh_vertex(b);

    bool ok = interior_dimer_closed_ok(g, heid0);
    double crit = 0;
    if (ok)
    {
        std::vector<int> all = ring;
        all.push_back(heid0);
        all.push_back(opid);
        double e_after = local_elastic_energy(g, all);
        int eindex = g.heidtoindex[heid0], opindex = g.heidtoindex[opid];
        int optype = g.he[opindex].type;
        double gbb = g.find_dg(g.he[p1index].type, etype, g.he[eindex].din) + g.find_dg(etype, g.he[n1index].type, g.he[n1index].din);
        gbb += g.find_dg(g.he[p2index].type, optype, g.he[opindex].din) + g.find_dg(optype, g.he[n2index].type, g.he[n2index].din);
        double df = (e_after - e_before) + gbb - g.mu[etype] + dg_conf;
        double p_remove = 2.0 / g.Nhe;
        double p_insert = (4.0 / nsurf_open) * 0.25; // loop pick * type; the 1/2 state choice is conf_factor
        crit = 0.25 * (p_remove / p_insert) * conf_factor * exp(-df / g.T); // K = 1/4; = Nsurf_open/Nhe * exp(-df/T)
    }

    if (ok && gsl_rng_uniform(rg) < crit)
    {
        g.Nboundary--;
        return 1;
    }

    // rejected: remove e and restore the open loop
    for (int heid : {n1, p1, n2, p2, heid0, opid})
    {
        int heindex = g.heidtoindex[heid];
        if (heid == n1 || heid == n2 || heid == heid0 || heid == opid)
            g.he[heindex].previd = -1;
        if (heid == p1 || heid == p2 || heid == heid0 || heid == opid)
            g.he[heindex].nextid = -1;
    }
    if (g.delete_edge(heid0) < 0)
    {
        std::cout << "ERROR in attempt_add_interior_dimer: could not delete edge" << std::endl;
        std::exit(-1);
    }
    g.update_index();
    for (int heid : {n1, p1, n2, p2})
        g.he[g.heidtoindex[heid]].boundary_index = bi;
    g.set_prev_next_boundary(n1, p1);
    g.set_prev_next_boundary(p1, n2);
    g.set_prev_next_boundary(n2, p2);
    g.set_prev_next_boundary(p2, n1);
    for (int vid : {a, b, c, d})
    {
        int vindex = g.vidtoindex[vid];
        g.update_geometry_vertex(vindex);
        g.update_normals_vertex(vindex);
        g.update_excluder_top_vertex(vindex);
    }
    g.update_neigh_vertex(a);
    g.update_neigh_vertex(b);
    return -1;
}

/***** Hole merge ******************************************************/
/* True if removing the halfedges in `removed` (both halves of each dimer)
 * and moving the outgoing halfedges in `moved` (with their opposites' far
 * ends) to a new vertex `to` would leave some vertex with a single dimer that
 * does not have one now. The assembly moves never make such a vertex, so no
 * move is allowed to. */
bool MC::creates_dangling_dimer(System &g, const std::set<int> &removed, const std::set<int> &moved, int to)
{
    std::map<int, int> deg_now, deg_after;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        deg_now[it->vin]++;
        if (!removed.count(it->id))
            deg_after[moved.count(it->id) ? to : it->vin]++;
    }
    for (std::map<int, int>::iterator it = deg_after.begin(); it != deg_after.end(); ++it)
        if (it->second == 1 && !(it->first != to && deg_now[it->first] == 1))
            return true;
    return false;
}

/* True if the halfedges not in `removed` are exactly one complete triangle.
 * Removal moves may take the structure down to a single triangle but no
 * further: the sweep treats Nhe == 6 as a triangle, and every move assumes
 * Nhe >= 6. Contacts broken by the removal only involve removed halfedges, so
 * a face made entirely of remaining halfedges survives it. */
bool MC::only_triangle_left(System &g, const std::set<int> &removed)
{
    if (g.Nhe - (int)removed.size() != 6)
        return false;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        int n1 = it->nextid;
        if (removed.count(it->id) || n1 == -1 || removed.count(n1))
            continue;
        int n2 = g.he[g.heidtoindex[n1]].nextid;
        if (n2 != -1 && !removed.count(n2) && g.he[g.heidtoindex[n2]].nextid == it->id)
            return true;
    }
    return false;
}

/* Number of dimers at vertex vid. */
int MC::vertex_degree(System &g, int vid)
{
    int n = 0;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        if (it->vin == vid)
            n++;
    return n;
}

/* Around the vertex heid points into, the outgoing halfedge that follows heid
 * on its left: its bonded next if it has one, otherwise the next halfedge
 * along its boundary loop. Following succ_he traces a complete face or a
 * boundary loop. -1 if the boundary links are missing. */
int MC::succ_he(System &g, int heid)
{
    int heindex = g.heidtoindex[heid];
    return g.he[heindex].nextid != -1 ? g.he[heindex].nextid : g.he[heindex].nextid_boundary;
}

/* Inverse of succ_he. */
int MC::pred_he(System &g, int heid)
{
    int heindex = g.heidtoindex[heid];
    return g.he[heindex].previd != -1 ? g.he[heindex].previd : g.he[heindex].previd_boundary;
}

/* The face or boundary loop through heid (following succ_he), starting with
 * heid. Empty if the links are broken. */
std::vector<int> MC::he_cycle(System &g, int heid)
{
    std::vector<int> cycle;
    int x = heid;
    do
    {
        cycle.push_back(x);
        x = succ_he(g, x);
        if (x == -1 || (int)cycle.size() > g.Nhe)
            return std::vector<int>();
    } while (x != heid);
    return cycle;
}

/* Remove a dimer e = a->b bordering a hole, breaking every contact the dimer
 * has (up to 4: at a and at b, on either side). Its two sides are cycles
 * (faces or boundary loops):
 *   hole | hole, different loops: the two holes merge into one loop
 *                (Nboundary decreases by 1);
 *   face | hole: the face opens into the hole; its other two edges stay
 *                bonded to each other as a wedge at the apex;
 *   pendant:     the same loop on both sides because a has no other dimer;
 *                the dimer leaves together with vertex a.
 * (face | face is attempt_remove_interior_dimer.) Any other dimer with the
 * same loop on both sides is never removed: that would split the structure
 * into two pieces.
 *
 * Relinking: with P = pred(e) and S = succ(op) at a, and Pb = pred(op) and
 * Sb = succ(e) at b, removing the edge links P -> S and Pb -> Sb along the
 * boundary (only Pb -> Sb for a pendant, whose P and S are op and e).
 *
 * Proposal: a boundary halfedge picked uniformly (either half of a hole|hole
 * dimer, the hole-side half of a face|hole dimer). Removal only, with no
 * reverse insertion move, so the acceptance min(1, exp(-df/T)) is not paired
 * with anything; df is counted as in the other removal moves (elastic,
 * contacts, -mu and the conformational terms). Only meaningful when addition
 * moves are off. */
int MC::attempt_remove_merge_dimer(System &g)
{
    if (g.boundary.size() == 0)
        return -1;
    int heid0 = g.boundary[gsl_rng_uniform_int(rg, g.boundary.size())];
    int eindex = g.heidtoindex[heid0];
    int opid = g.he[eindex].opid;
    int opindex = g.heidtoindex[opid];
    int a = g.he[eindex].vin, b = g.he[eindex].vout;

    int deg_a = 0, deg_b = 0;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        if (it->vin == a)
            deg_a++;
        if (it->vin == b)
            deg_b++;
    }
    std::vector<int> cyc_e = he_cycle(g, heid0);
    std::vector<int> cyc_op = he_cycle(g, opid);
    if (cyc_e.empty() || cyc_op.empty())
        return -1;
    bool pendant = false;
    if (std::find(cyc_e.begin(), cyc_e.end(), opid) != cyc_e.end())
    {
        // same loop on both sides: only a pendant dimer (exactly one free end)
        if ((deg_a == 1) == (deg_b == 1))
            return -1;
        pendant = true;
        if (deg_b == 1)
        {
            // orient so that a is the free end
            std::swap(heid0, opid);
            std::swap(eindex, opindex);
            std::swap(a, b);
            std::swap(cyc_e, cyc_op);
        }
    }
    bool op_hole = (g.is_boundary(opid) > 0);
    if (!op_hole && cyc_op.size() != 3)
        return -1; // op must then lie in a complete triangular face
    if (g.Nhe - 2 < 6 || (g.Nhe - 2 == 6 && !only_triangle_left(g, {heid0, opid})))
        return -1; // keep at least a triangle (see only_triangle_left)

    int P = pred_he(g, heid0);  // into a, before e
    int S = succ_he(g, opid);   // out of a, after op
    int Pb = pred_he(g, opid);  // into b, before op
    int Sb = succ_he(g, heid0); // out of b, after e
    if (P == -1 || S == -1 || Pb == -1 || Sb == -1)
        return -1;

    // contacts broken (x -> y carries the drug state of y)
    bool c_Pe = (g.he[eindex].previd != -1);
    bool c_eSb = (g.he[eindex].nextid != -1);
    bool c_Pbop = (g.he[opindex].previd != -1);
    bool c_opS = (g.he[opindex].nextid != -1);
    int Pindex = g.heidtoindex[P], Sindex = g.heidtoindex[S];
    int Pbindex = g.heidtoindex[Pb], Sbindex = g.heidtoindex[Sb];
    if (g.he[eindex].din != 0 || g.he[opindex].din != 0 || (c_eSb && g.he[Sbindex].din != 0) || (c_opS && g.he[Sindex].din != 0))
        return -1; // no drug bound to the dimer or at its contacts
    if (creates_dangling_dimer(g, {heid0, opid}, std::set<int>(), -1))
        return -1; // never leave a vertex with a single dimer

    // halfedges whose elastic terms change (see local_elastic_energy)
    std::vector<int> ring = {P, S, Pb, Sb};
    for (int h : {P, S, Pb, Sb})
        ring.push_back(g.he[g.heidtoindex[h]].opid);
    std::sort(ring.begin(), ring.end());
    ring.erase(std::unique(ring.begin(), ring.end()), ring.end());
    ring.erase(std::remove(ring.begin(), ring.end(), heid0), ring.end());
    ring.erase(std::remove(ring.begin(), ring.end(), opid), ring.end());
    std::vector<int> all = ring;
    all.push_back(heid0);
    all.push_back(opid);

    double e_before = local_elastic_energy(g, all);
    double tb[3], ta[3];
    if (removal_log)
        local_elastic_terms(g, all, tb);
    int etype = g.he[eindex].type, optype = g.he[opindex].type;
    double gbb = 0;
    if (c_Pe)
        gbb += g.find_dg(g.he[Pindex].type, etype, g.he[eindex].din);
    if (c_eSb)
        gbb += g.find_dg(etype, g.he[Sbindex].type, g.he[Sbindex].din);
    if (c_Pbop)
        gbb += g.find_dg(g.he[Pbindex].type, optype, g.he[opindex].din);
    if (c_opS)
        gbb += g.find_dg(optype, g.he[Sindex].type, g.he[Sindex].din);
    double dg_conf = conf_free_energy(g, {heid0});

    // tentatively break the contacts (e and op are excluded from the after-sum)
    if (c_Pe)
        g.he[Pindex].nextid = -1;
    if (c_eSb)
        g.he[Sbindex].previd = -1;
    if (c_Pbop)
        g.he[Pbindex].nextid = -1;
    if (c_opS)
        g.he[Sindex].previd = -1;
    double e_after = local_elastic_energy(g, ring);
    if (removal_log)
        local_elastic_terms(g, ring, ta);

    double df = (e_after - e_before) - gbb + g.mu[etype] - dg_conf;
    double crit = exp(-df / g.T);
    if (!(gsl_rng_uniform(rg) < crit))
    {
        if (c_Pe)
            g.he[Pindex].nextid = heid0;
        if (c_eSb)
            g.he[Sbindex].previd = heid0;
        if (c_Pbop)
            g.he[Pbindex].nextid = opid;
        if (c_opS)
            g.he[Sindex].previd = opid;
        return -1;
    }
    if (removal_log)
        log_removal(g, "merge", {heid0, opid}, tb, ta, gbb, dg_conf, df);

    // the merged loop keeps e's boundary index
    int bi = g.he[eindex].boundary_index;
    std::vector<int> merged;
    for (int h : cyc_e)
        if (h != heid0)
            merged.push_back(h);
    if (!pendant)
    {
        for (int h : cyc_op)
            if (h != opid)
                merged.push_back(h);
    }
    merged.erase(std::remove(merged.begin(), merged.end(), opid), merged.end());
    g.he[eindex].nextid = -1;
    g.he[eindex].previd = -1;
    g.he[opindex].nextid = -1;
    g.he[opindex].previd = -1;
    if (g.delete_edge(heid0) < 0)
    {
        std::cout << "ERROR in attempt_remove_merge_dimer: could not delete edge" << std::endl;
        std::exit(-1);
    }
    std::vector<int> neigh_a; // vertices that may list a as a non-bonded neighbor
    if (pendant)
    {
        neigh_a = g.v[g.vidtoindex[a]].vneigh;
        g.delete_vertex(a);
    }
    g.update_index();
    for (int h : merged)
        g.he[g.heidtoindex[h]].boundary_index = bi;
    if (!pendant)
        g.set_prev_next_boundary(P, S);
    g.set_prev_next_boundary(Pb, Sb);
    // boundary links follow the bonds that remain (e.g. the wedge left by an opened face)
    for (int h : merged)
    {
        int hindex = g.heidtoindex[h];
        if (g.he[hindex].nextid != -1)
            g.set_prev_next_boundary(h, g.he[hindex].nextid);
    }
    if (op_hole && !pendant)
        g.Nboundary--;

    std::vector<int> vids = {b, g.he[g.heidtoindex[Sb]].vout};
    if (!pendant)
    {
        vids.push_back(a);
        vids.push_back(g.he[g.heidtoindex[S]].vout);
    }
    for (int vid : vids)
    {
        int vindex = g.vidtoindex[vid];
        g.update_geometry_vertex(vindex);
        g.update_normals_vertex(vindex);
        g.update_excluder_top_vertex(vindex);
    }
    if (!pendant)
        g.update_neigh_vertex(a);
    g.update_neigh_vertex(b);
    for (int vid : neigh_a)
        if (g.vidtoindex[vid] != -1)
            g.update_neigh_vertex(vid);
    return 1;
}

/***** Removing a group of dimers ***************************************/
/* Used by attempt_release_fragment. F holds both halfedges of every dimer in the group.
 * Contacts inside the group stay (the group leaves together); contacts
 * between the group and the rest are broken. Around each vertex the group
 * touches, a remaining halfedge whose successor is in F is relinked to the
 * next remaining one in rotational order (x -> succ(op(x)) skips F). */
bool MC::group_prepare(System &g, const std::set<int> &F, GroupRemoval &gr)
{
    gr = GroupRemoval();
    std::set<int> touched_v;
    for (int h : F)
    {
        int hi = g.heidtoindex[h];
        touched_v.insert(g.he[hi].vin);
        touched_v.insert(g.he[hi].vout);
    }
    std::set<int> kept_v; // touched vertices that keep a dimer
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        if (F.count(it->id))
            continue;
        if (touched_v.count(it->vin) || touched_v.count(it->vout))
            gr.ring.push_back(it->id);
        if (touched_v.count(it->vin))
            kept_v.insert(it->vin);
        int x = succ_he(g, it->id);
        if (x == -1)
            return false;
        if (!F.count(x))
            continue;
        int guard = 0;
        while (x != -1 && F.count(x) && guard++ <= g.Nhe)
            x = succ_he(g, g.he[g.heidtoindex[x]].opid);
        if (x == -1 || F.count(x))
            return false;
        gr.new_succ[it->id] = x;
    }
    for (int v : touched_v)
        if (!kept_v.count(v))
            gr.vfree.push_back(v);
    gr.kept_v.assign(kept_v.begin(), kept_v.end());

    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        if (it->nextid != -1 && F.count(it->id) != F.count(it->nextid))
        {
            int nindex = g.heidtoindex[it->nextid];
            gr.broken.push_back(std::make_pair(it->id, it->nextid));
            gr.gbb += g.find_dg(it->type, g.he[nindex].type, g.he[nindex].din);
        }
    }

    // boundary loops through the group or the relinked halfedges (they are replaced)
    std::set<int> old_loops;
    std::vector<int> through(F.begin(), F.end());
    for (auto &kv : gr.new_succ)
        through.push_back(kv.first);
    for (int h : through)
    {
        std::vector<int> c = he_cycle(g, h);
        if (c.empty())
            return false;
        bool loop = false;
        for (int x : c)
        {
            int xi = g.heidtoindex[x];
            if (g.he[xi].nextid == -1 || g.he[xi].previd == -1)
                loop = true;
        }
        if (loop)
            old_loops.insert(*std::min_element(c.begin(), c.end()));
    }
    gr.old_loops = old_loops.size();
    return true;
}

/* Break (do = true) or restore the contacts between the group and the rest. */
void MC::group_break_contacts(System &g, const GroupRemoval &gr, bool do_break)
{
    for (auto &c : gr.broken)
    {
        g.he[g.heidtoindex[c.first]].nextid = do_break ? -1 : c.second;
        g.he[g.heidtoindex[c.second]].previd = do_break ? -1 : c.first;
    }
}

/* Delete the group (its dimers and the vertices left with none) and relink the
 * boundary; the contacts to the rest must already be broken. Every boundary
 * loop through a relinked halfedge gets a fresh boundary index. */
void MC::group_commit(System &g, const std::set<int> &F, const GroupRemoval &gr)
{
    std::map<int, int> succ_after;
    std::vector<std::vector<int>> new_loops;
    for (auto &kv : gr.new_succ)
    {
        int h = kv.first;
        if (succ_after.count(h))
            continue;
        std::vector<int> c;
        bool loop = false;
        int x = h;
        do
        {
            int xi = g.heidtoindex[x];
            std::map<int, int>::const_iterator ns = gr.new_succ.find(x);
            int nx = (ns != gr.new_succ.end()) ? ns->second : succ_he(g, x);
            succ_after[x] = nx;
            c.push_back(x);
            if (g.he[xi].nextid == -1 || g.he[xi].previd == -1)
                loop = true;
            x = nx;
            if (x == -1 || (int)c.size() > g.Nhe)
            {
                std::cout << "ERROR in group_commit: broken boundary links" << std::endl;
                std::exit(-1);
            }
        } while (x != h);
        if (loop)
            new_loops.push_back(c);
    }
    int bi = -1;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        bi = std::max(bi, it->boundary_index);
    for (auto &c : new_loops)
    {
        bi++;
        for (int x : c)
            g.he[g.heidtoindex[x]].boundary_index = bi;
    }

    std::vector<int> neigh_update;
    for (int vid : gr.vfree)
    {
        std::vector<int> &vn = g.v[g.vidtoindex[vid]].vneigh;
        neigh_update.insert(neigh_update.end(), vn.begin(), vn.end());
    }
    for (int h : F)
    {
        int hi = g.heidtoindex[h];
        g.he[hi].nextid = -1;
        g.he[hi].previd = -1;
    }
    for (int h : F)
    {
        if (g.heidtoindex[h] == -1)
            continue; // already deleted with its opposite
        if (g.delete_edge(h) < 0)
        {
            std::cout << "ERROR in group_commit: could not delete edge" << std::endl;
            std::exit(-1);
        }
        g.update_index();
    }
    for (int vid : gr.vfree)
    {
        g.delete_vertex(vid);
        g.update_index();
    }

    for (auto &c : new_loops)
        for (int x : c)
            g.set_prev_next_boundary(x, succ_after[x]);
    g.Nboundary += (int)new_loops.size() - gr.old_loops;

    std::set<int> vids(gr.kept_v.begin(), gr.kept_v.end());
    for (int h : gr.ring)
    {
        int hi = g.heidtoindex[h];
        vids.insert(g.he[hi].vin);
        vids.insert(g.he[hi].vout);
    }
    for (int vid : vids)
    {
        int vindex = g.vidtoindex[vid];
        g.update_geometry_vertex(vindex);
        g.update_normals_vertex(vindex);
        g.update_excluder_top_vertex(vindex);
    }
    for (int vid : gr.kept_v)
        g.update_neigh_vertex(vid);
    for (int vid : neigh_update)
        if (g.vidtoindex[vid] != -1)
            g.update_neigh_vertex(vid);
}

/***** Fragment release ************************************************/
/* Release a piece of the structure that is attached to the rest through a
 * single vertex v0 (e.g. a triangle left hanging by one corner once the shell
 * around it has been removed). The piece leaves in one step, breaking only
 * the contacts across v0 between it and the rest; its internal contacts leave
 * intact with it.
 *
 * Proposal: a vertex v0 picked uniformly. Cutting the structure at v0 splits
 * its dimers into connected pieces; the largest stays and one of the others
 * with at least 2 dimers is picked uniformly (a single dangling dimer is left
 * to attempt_remove_merge_dimer).
 *
 * df = (elastic energy after - before) - (contacts broken across v0), so the
 * piece's own strain is released and it is not charged mu or any
 * conformational term. Removal only, accepted with min(1, exp(-df/T)).
 *
 * The relinking and deletion are done by group_prepare / group_commit. */
int MC::attempt_release_fragment(System &g)
{
    if (g.Nv < 3)
        return -1;
    int v0 = g.v[gsl_rng_uniform_int(rg, g.Nv)].vid;

    // connected pieces of the structure with v0 cut out, labelled by vertex
    std::map<int, int> piece_of;
    int npiece = 0;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        if (it->vin != v0 || piece_of.count(it->vout))
            continue;
        std::vector<int> stack = {it->vout};
        piece_of[it->vout] = npiece;
        while (!stack.empty())
        {
            int u = stack.back();
            stack.pop_back();
            for (vector<HE>::iterator jt = g.he.begin(); jt != g.he.end(); ++jt)
            {
                if (jt->vin == u && jt->vout != v0 && !piece_of.count(jt->vout))
                {
                    piece_of[jt->vout] = npiece;
                    stack.push_back(jt->vout);
                }
            }
        }
        npiece++;
    }
    if (npiece < 2)
        return -1;

    // halfedges per piece (an edge belongs to the piece of its endpoint other than v0)
    std::vector<int> nhe(npiece, 0);
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        int u = (it->vin != v0) ? it->vin : it->vout;
        if (!piece_of.count(u))
            return -1; // not connected to v0: should not happen
        nhe[piece_of[u]]++;
    }
    int keep = std::max_element(nhe.begin(), nhe.end()) - nhe.begin();
    std::vector<int> cand;
    for (int p = 0; p < npiece; p++)
        if (p != keep && nhe[p] >= 4)
            cand.push_back(p);
    if (cand.empty())
        return -1;
    int piece = cand[gsl_rng_uniform_int(rg, cand.size())];

    std::set<int> F; // the piece's halfedges
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        int u = (it->vin != v0) ? it->vin : it->vout;
        if (piece_of[u] == piece)
        {
            F.insert(it->id);
            if (it->din != 0)
                return -1; // no drug bound to the piece
        }
    }
    if (g.Nhe - (int)F.size() < 6 || (g.Nhe - (int)F.size() == 6 && !only_triangle_left(g, F)))
        return -1; // keep at least a triangle (see only_triangle_left)
    if (creates_dangling_dimer(g, F, std::set<int>(), -1))
        return -1; // never leave a vertex with a single dimer

    GroupRemoval gr;
    if (!group_prepare(g, F, gr))
        return -1;
    std::vector<int> all = gr.ring;
    all.insert(all.end(), F.begin(), F.end());
    double e_before = local_elastic_energy(g, all);
    double tb[3], ta[3];
    if (removal_log)
        local_elastic_terms(g, all, tb);
    group_break_contacts(g, gr, true); // the piece is excluded from the after-sum
    double e_after = local_elastic_energy(g, gr.ring);
    if (removal_log)
        local_elastic_terms(g, gr.ring, ta);

    double df = (e_after - e_before) - gr.gbb;
    double crit = exp(-df / g.T);
    if (!(gsl_rng_uniform(rg) < crit))
    {
        group_break_contacts(g, gr, false);
        return -1;
    }
    if (removal_log)
        log_removal(g, "fragment", std::vector<int>(F.begin(), F.end()), tb, ta, gr.gbb, 0.0, df);
    group_commit(g, F, gr);
    fragmentdimers += (int)F.size() / 2;
    return 1;
}

/***** Chain removal ***************************************************/
/* True if halfedge heid is one side of a complete triangle. */
bool MC::in_triangle(System &g, int heid)
{
    int n1 = g.he[g.heidtoindex[heid]].nextid;
    if (n1 == -1)
        return false;
    int n2 = g.he[g.heidtoindex[n1]].nextid;
    return n2 != -1 && g.he[g.heidtoindex[n2]].nextid == heid;
}

/* Remove a chain of dimers that are in no triangle (no complete face on
 * either side). Merge and interior removals can leave such dimers, joined end
 * to end into paths and closed loops; none of the single-dimer removal moves
 * apply to them, and removing any one of them would leave a vertex with a
 * single dimer, which no move may do (creates_dangling_dimer).
 *
 * Proposal: a dimer d in no triangle, picked uniformly. The chain is d plus
 * the dimers reached from its ends through vertices that hold exactly two
 * dimers (the other dimer at such a vertex is then in no triangle either).
 * It stops at vertices holding 3 or more dimers, or closes into a loop.
 *
 * The chain leaves in one step, like the piece in attempt_release_fragment:
 * the contacts between the chain and the rest are broken, the contacts inside
 * it leave with it, and no mu or conformational term is charged:
 *   df = (elastic energy after - before) - (contacts broken).
 * If the remaining structure falls into several pieces, the largest stays and
 * the others leave with the chain (as in attempt_release_fragment).
 *
 * If the chain is the whole structure (a loop or path with nothing else), it
 * dissolves into separate dimers: all its contacts are broken and the system
 * is left empty. That is only allowed with allow_trimer_moves, the one other
 * move that can empty the system (and nucleate from nothing).
 *
 * Rejected if a drug is bound to any removed dimer, if it would leave a
 * vertex with a single dimer, or if less than a triangle would remain.
 * Removal only, accepted with min(1, exp(-df/T)). */
int MC::attempt_remove_chain(System &g)
{
    std::vector<int> cand; // one halfedge per dimer in no triangle
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        if (it->id < it->opid && !in_triangle(g, it->id) && !in_triangle(g, it->opid))
            cand.push_back(it->id);
    if (cand.empty())
        return -1;
    int d = cand[gsl_rng_uniform_int(rg, cand.size())];

    // dimers at each vertex (halfedges pointing into it)
    std::map<int, std::vector<int>> into;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        into[it->vout].push_back(it->id);

    std::set<int> F; // halfedges of the chain (both halves of each dimer)
    int dindex = g.heidtoindex[d];
    F.insert(d);
    F.insert(g.he[dindex].opid);
    // walk out of each end of d: h points into the vertex we are at
    int starts[2] = {d, g.he[dindex].opid};
    for (int s = 0; s < 2; s++)
    {
        int h = starts[s];
        for (int guard = 0; guard <= g.Nhe; guard++)
        {
            int u = g.he[g.heidtoindex[h]].vout;
            const std::vector<int> &at = into[u];
            if (at.size() != 2)
                break; // end of the chain
            int other_in = (F.count(at[0]) || F.count(g.he[g.heidtoindex[at[0]]].opid)) ? at[1] : at[0];
            int other_out = g.he[g.heidtoindex[other_in]].opid; // leaves u
            if (F.count(other_in))
                break; // closed loop
            if (in_triangle(g, other_in) || in_triangle(g, other_out))
                break; // cannot happen at a vertex with two dimers, but stop if it does
            F.insert(other_in);
            F.insert(other_out);
            h = other_out;
        }
    }
    int nchain = (int)F.size() / 2;

    bool whole = ((int)F.size() == g.Nhe);
    if (!whole)
    {
        // pieces of what remains, by vertex; all but the largest leave too
        std::map<int, int> piece_of;
        std::map<int, std::vector<int>> nbr;
        for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
            if (!F.count(it->id))
                nbr[it->vin].push_back(it->vout);
        int npiece = 0;
        std::vector<int> nhe;
        for (auto &kv : nbr)
        {
            if (piece_of.count(kv.first))
                continue;
            std::vector<int> stack = {kv.first};
            piece_of[kv.first] = npiece;
            while (!stack.empty())
            {
                int u = stack.back();
                stack.pop_back();
                for (int w : nbr[u])
                    if (!piece_of.count(w))
                    {
                        piece_of[w] = npiece;
                        stack.push_back(w);
                    }
            }
            npiece++;
        }
        if (npiece > 1)
        {
            nhe.assign(npiece, 0);
            for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
                if (!F.count(it->id))
                    nhe[piece_of[it->vin]]++;
            int keep = std::max_element(nhe.begin(), nhe.end()) - nhe.begin();
            for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
                if (!F.count(it->id) && piece_of[it->vin] != keep)
                    F.insert(it->id);
        }
    }
    for (int h : F)
        if (g.he[g.heidtoindex[h]].din != 0)
            return -1; // no drug bound to a removed dimer

    if (whole)
    {
        if (!allow_trimer_moves)
            return -1;
        std::vector<int> all(F.begin(), F.end());
        double e_before = local_elastic_energy(g, all);
        double gbb = 0; // every contact is broken
        for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
            if (it->nextid != -1)
            {
                int nindex = g.heidtoindex[it->nextid];
                gbb += g.find_dg(it->type, g.he[nindex].type, g.he[nindex].din);
            }
        double df = -e_before - gbb;
        if (!(gsl_rng_uniform(rg) < exp(-df / g.T)))
            return -1;
        GroupRemoval gr;
        if (!group_prepare(g, F, gr))
            return -1;
        group_commit(g, F, gr);
        g.update_index();
        g.update_boundary();
        g.Nboundary = 1; // empty system, as left by attempt_remove_trimer_dimer
        g.Nboundarylast = 0;
        chaindimers += nchain;
        std::cout << "chain removal: whole structure (" << nchain << " dimers) dissolved" << std::endl;
        return 1;
    }

    if (g.Nhe - (int)F.size() < 6 || (g.Nhe - (int)F.size() == 6 && !only_triangle_left(g, F)))
        return -1; // keep at least a triangle (see only_triangle_left)
    if (creates_dangling_dimer(g, F, std::set<int>(), -1))
        return -1; // never leave a vertex with a single dimer

    GroupRemoval gr;
    if (!group_prepare(g, F, gr))
        return -1;
    std::vector<int> all = gr.ring;
    all.insert(all.end(), F.begin(), F.end());
    double e_before = local_elastic_energy(g, all);
    group_break_contacts(g, gr, true); // the chain is excluded from the after-sum
    double e_after = local_elastic_energy(g, gr.ring);

    double df = (e_after - e_before) - gr.gbb;
    if (!(gsl_rng_uniform(rg) < exp(-df / g.T)))
    {
        group_break_contacts(g, gr, false);
        return -1;
    }
    group_commit(g, F, gr);
    chaindimers += (int)F.size() / 2;
    return 1;
}

/***** Vertex split ****************************************************/
/* Split a vertex v0 into two, moving one group of its dimers to a new vertex
 * v1 at the same position. A vertex is only where dimer ends meet: dimers
 * that have no contact with each other there do not interact, so nothing
 * should keep them pinned together (e.g. two patches of triangles joined at
 * one vertex, which otherwise hinge freely about it).
 *
 * Around v0 the dimers are ordered by rotation (succ_he); between consecutive
 * ones is either a contact or a gap. The split cuts this rotation at two
 * places and moves the arc between them to v1. Allowed cuts:
 *   two gaps (no contact broken), or
 *   one gap and one contact that is not part of a complete triangle (the
 *   same event as attempt_fission, without its restrictions).
 * If the rotation at v0 already consists of separate cycles, a whole cycle
 * can also be moved with no cut at all.
 * A split that would leave the two groups unconnected is rejected (that is a
 * fragment, see attempt_release_fragment).
 *
 * Proposal: a vertex picked uniformly, then one allowed split of it picked
 * uniformly. df = (elastic energy after - before) - (contact broken, if
 * any); positions are unchanged, so with no contact broken df = 0. Accepted
 * with min(1, exp(-df/T)); no reverse move is paired with it. v0 and v1
 * start on top of each other, so they are exempt from check_overlap_g until
 * vertex moves separate them (System::update_split_partners). */
int MC::attempt_split_vertex(System &g)
{
    if (g.Nv < 3)
        return -1;
    int v0 = g.v[gsl_rng_uniform_int(rg, g.Nv)].vid;
    if (g.v[g.vidtoindex[v0]].split_partner != -1)
        return -1; // still on top of an earlier split partner

    // rotation cycles: outgoing halfedges g_0, g_1, ... with g_{k+1} = succ(op(g_k));
    // slot k lies between op(g_k) and g_{k+1}
    std::vector<int> outs;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        if (it->vin == v0)
            outs.push_back(it->id);
    if (outs.size() < 2)
        return -1;
    std::set<int> seen;
    std::vector<std::vector<int>> rots;
    for (int g0 : outs)
    {
        if (seen.count(g0))
            continue;
        std::vector<int> seq;
        int x = g0;
        do
        {
            seq.push_back(x);
            seen.insert(x);
            x = succ_he(g, g.he[g.heidtoindex[x]].opid);
            if (x == -1 || g.he[g.heidtoindex[x]].vin != v0 || seq.size() > outs.size())
                return -1;
        } while (x != g0);
        rots.push_back(seq);
    }

    // candidate splits: {rotation, i, j} cuts slots i and j (arc g_{i+1}..g_j
    // moves); i = -1 moves the whole rotation cycle
    struct Split
    {
        int r, i, j;
    };
    std::vector<Split> cands;
    if (rots.size() > 1)
        for (int r = 0; r < (int)rots.size(); r++)
            cands.push_back({r, -1, -1});
    for (int r = 0; r < (int)rots.size(); r++)
    {
        int n = rots[r].size();
        if (n < 2)
            continue;
        std::vector<int> ok(n), contact(n);
        for (int k = 0; k < n; k++)
        {
            int in = g.he[g.heidtoindex[rots[r][k]]].opid;
            int out = rots[r][(k + 1) % n];
            int ini = g.heidtoindex[in], outi = g.heidtoindex[out];
            contact[k] = (g.he[ini].nextid != -1);
            bool face = contact[k] && g.he[outi].nextid != -1 && g.he[g.heidtoindex[g.he[outi].nextid]].nextid == in;
            ok[k] = !face && !(contact[k] && g.he[outi].din != 0);
        }
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++)
                if (ok[i] && ok[j] && contact[i] + contact[j] <= 1)
                    cands.push_back({r, i, j});
    }
    if (cands.empty())
        return -1;
    Split c = cands[gsl_rng_uniform_int(rg, cands.size())];
    std::vector<int> &rot = rots[c.r];
    int n = rot.size();

    std::vector<int> arc; // outgoing halfedges that move to v1
    int in_i = -1, out_i = -1, in_j = -1, out_j = -1;
    if (c.i == -1)
        arc = rot;
    else
    {
        for (int k = c.i + 1; k <= c.j; k++)
            arc.push_back(rot[k]);
        in_i = g.he[g.heidtoindex[rot[c.i]]].opid;
        out_i = rot[(c.i + 1) % n];
        in_j = g.he[g.heidtoindex[rot[c.j]]].opid;
        out_j = rot[(c.j + 1) % n];
    }
    std::set<int> arcset(arc.begin(), arc.end());

    // the two groups must stay connected through the rest of the structure
    {
        const int v1tag = -2;
        std::map<int, std::vector<int>> adj;
        for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        {
            int a = it->vin, b = it->vout;
            if (arcset.count(it->id))
                a = v1tag;
            if (arcset.count(it->opid))
                b = v1tag;
            adj[a].push_back(b);
        }
        std::set<int> reached = {v0};
        std::vector<int> stack = {v0};
        while (!stack.empty())
        {
            int u = stack.back();
            stack.pop_back();
            for (int w : adj[u])
                if (!reached.count(w))
                {
                    reached.insert(w);
                    stack.push_back(w);
                }
        }
        if (!reached.count(v1tag))
            return -1;
    }

    // never leave a vertex with a single dimer; -2 stands for the new vertex
    if (creates_dangling_dimer(g, std::set<int>(), arcset, -2))
        return -1;

    // contact broken at a cut, if any
    std::vector<std::pair<int, int>> broken;
    if (c.i != -1)
    {
        for (std::pair<int, int> s : {std::make_pair(in_i, out_i), std::make_pair(in_j, out_j)})
            if (g.he[g.heidtoindex[s.first]].nextid != -1)
                broken.push_back(s);
    }
    double gbb = 0;
    for (auto &s : broken)
    {
        int ini = g.heidtoindex[s.first], outi = g.heidtoindex[s.second];
        gbb += g.find_dg(g.he[ini].type, g.he[outi].type, g.he[outi].din);
    }

    // boundary loops through the cuts (they are replaced)
    std::set<int> old_loops;
    if (c.i != -1)
    {
        for (int h : {in_i, in_j})
        {
            std::vector<int> cyc = he_cycle(g, h);
            if (cyc.empty())
                return -1;
            old_loops.insert(*std::min_element(cyc.begin(), cyc.end()));
        }
    }

    // elastic terms that change (positions are unchanged; only contacts and
    // boundary status at v0 change)
    std::vector<int> ring;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
        if (it->vin == v0 || it->vout == v0)
            ring.push_back(it->id);
    double e_before = local_elastic_energy(g, ring);
    for (auto &s : broken)
    {
        g.he[g.heidtoindex[s.first]].nextid = -1;
        g.he[g.heidtoindex[s.second]].previd = -1;
    }
    double e_after = local_elastic_energy(g, ring);
    double df = (e_after - e_before) - gbb;
    double crit = exp(-df / g.T);
    if (!(gsl_rng_uniform(rg) < crit))
    {
        for (auto &s : broken)
        {
            g.he[g.heidtoindex[s.first]].nextid = s.second;
            g.he[g.heidtoindex[s.second]].previd = s.first;
        }
        return -1;
    }

    // new vertex on top of v0, carrying the arc
    double co[3];
    for (int k = 0; k < 3; k++)
        co[k] = g.v[g.vidtoindex[v0]].co[k];
    g.add_vertex(co);
    int v1 = g.Nvlast - 1;
    auto move_arc = [&](int from, int to) {
        for (int x : arc)
        {
            int xi = g.heidtoindex[x];
            int opx = g.he[xi].opid;
            if (g.he[xi].vin == from)
                g.he[xi].vin = to;
            if (g.he[g.heidtoindex[opx]].vout == from)
                g.he[g.heidtoindex[opx]].vout = to;
            g.update_half_edge(x);
            g.update_half_edge(opx);
        }
        g.update_index();
    };
    move_arc(v0, v1);
    g.v[g.vidtoindex[v0]].split_partner = v1;
    g.v[g.vidtoindex[v1]].split_partner = v0;
    // rebuild v0's own list first: it can hold vertices deleted since it was
    // last updated, which update_neigh_vertex_and_neigh would dereference
    g.update_neigh_vertex(v0);
    g.update_neigh_vertex(v1);
    g.update_neigh_vertex_and_neigh(v0);
    g.update_neigh_vertex_and_neigh(v1);

    bool overlap = (g.check_overlap_g(v0) < 0 || g.check_overlap_g(v1) < 0);
    std::vector<int> around;
    for (int vid : {v0, v1})
    {
        std::vector<int> &vn = g.v[g.vidtoindex[vid]].vneigh;
        around.insert(around.end(), vn.begin(), vn.end());
    }
    for (int vid : around)
        if (!overlap && vid != v0 && vid != v1 && g.check_overlap_g(vid) < 0)
            overlap = true;
    if (overlap)
    {
        // undo: arc back onto v0, drop v1, restore the contacts
        move_arc(v1, v0);
        g.v[g.vidtoindex[v0]].split_partner = -1;
        g.delete_vertex(v1);
        g.update_index();
        for (auto &s : broken)
        {
            g.he[g.heidtoindex[s.first]].nextid = s.second;
            g.he[g.heidtoindex[s.second]].previd = s.first;
        }
        g.update_neigh_vertex(v0);
        g.update_neigh_vertex_and_neigh(v0);
        for (int vid : around)
            if (vid != v0 && vid != v1 && g.vidtoindex[vid] != -1)
                g.update_neigh_vertex(vid);
        return -1;
    }

    // relink the boundary at the cuts: in_i -> out_j stays at v0, in_j -> out_i is at v1
    if (c.i != -1)
    {
        std::map<int, int> relink = {{in_i, out_j}, {in_j, out_i}};
        std::vector<std::vector<int>> new_loops;
        std::set<int> done;
        for (int h : {in_i, in_j})
        {
            if (done.count(h))
                continue;
            std::vector<int> cyc;
            int x = h;
            do
            {
                cyc.push_back(x);
                done.insert(x);
                x = relink.count(x) ? relink[x] : succ_he(g, x);
                if (x == -1 || (int)cyc.size() > g.Nhe)
                {
                    std::cout << "ERROR in attempt_split_vertex: broken boundary links" << std::endl;
                    std::exit(-1);
                }
            } while (x != h);
            new_loops.push_back(cyc);
        }
        int bi = -1;
        for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
            bi = std::max(bi, it->boundary_index);
        for (auto &cyc : new_loops)
        {
            bi++;
            for (int x : cyc)
                g.he[g.heidtoindex[x]].boundary_index = bi;
        }
        g.set_prev_next_boundary(in_i, out_j);
        g.set_prev_next_boundary(in_j, out_i);
        for (auto &cyc : new_loops)
            for (int x : cyc)
                if (g.he[g.heidtoindex[x]].nextid != -1)
                    g.set_prev_next_boundary(x, g.he[g.heidtoindex[x]].nextid);
        g.Nboundary += (int)new_loops.size() - (int)old_loops.size();
    }

    for (int vid : {v0, v1})
    {
        int vindex = g.vidtoindex[vid];
        g.update_geometry_vertex(vindex);
        g.update_normals_vertex(vindex);
        g.update_excluder_top_vertex(vindex);
    }
    return 1;
}

int MC::attempt_add_drug(System &g, int heid0)
{

    //std::cout << "in attempt adding drug " << heid0 <<endl;
    //std::cout << " g.Nd is " <<g.Nd<<endl;
    int heindex0 = g.heidtoindex[heid0];
    if (g.is_boundary(heid0) > 0)
    {
        return (-1);
    }
    if (g.he[heindex0].din == 1)
        return 0; //already has drug
    int hetype = g.he[heindex0].type;
    //int nexttype = -1;
    int previd0 = g.he[heindex0].previd;
    if (previd0 == -1)
    {
        return -1;
    } //
    int previndex0 = g.heidtoindex[previd0];

    //if (hetype == 1 || hetype == 2 || g.he[previndex0].type==1) //nexttype == 1 || nexttype == 2 ) //
    //{
    //    return -1;
    //}
    double e1 = 0; //(g.gdrug-g.mudrug);
                   // int previd0 = g.he[heindex0].previd;

    // if (previd0 != -1)
    // {

    e1 += g.dimer_bend_energy(previndex0);
    e1 += g.find_dg(g.he[previndex0].type, hetype, 0);
    //}

    g.he[heindex0].din = 1;

    double e2 = 0;
    //if (previd0 != -1)
    //{
    //int previndex0 = g.heidtoindex[previd0];
    e2 += g.dimer_bend_energy(previndex0);
    e2 += g.find_dg(g.he[previndex0].type, hetype, 1);
    //}
    //else
    //{
    //  e2 += (g.gdrug-g.mudrug);
    //}
    //std::cout << "Energy to add drug is " << e2 - e1 << " and should be -4.9" << endl;
    double crit = exp((-(e2 - e1)) / g.T);
    if (gsl_rng_uniform(rg) < crit)
    {
        //std::cout << "drug added on edge " << heindex0 <<endl;
        //std::cout << "prev is " << g.he[heindex0].previd <<endl;
        //std::cout << "prev is " << g.he[heindex0].previd <<endl;
        //std::cout<<"edgetype is " << hetype <<endl;

        //std::cout << " de is is " <<e2-e1<<endl;
        //std::cout << "crit is" << crit<<endl;
        g.update_half_edge(heid0);
        g.Nd++;
        //std::cout << " 010 g.Nd is " <<g.Nd<<endl;
        return 1;
    }
    else
    {
        g.he[heindex0].din = 0;
        return -1;
    }
}
int MC::attempt_remove_drug(System &g, int heid0)
{
    //std::cout << "in attempt remove drug " << heid0 <<endl;
    //std::cout << " g.Nd is " <<g.Nd<<endl;
    /* no drug on boundary*/
    int heindex0 = g.heidtoindex[heid0];
    int previd0 = g.he[heindex0].previd;
    if (previd0 == -1)
    {
        return -1;
    }
    //if (previd0==-1 && g.he[heindex0].din!=0) { std::cout <<"WRONG DRUG POSITION N REMOVE" <<endl; std::exit(-1);}

    if (g.he[heindex0].din == 0)
        return 0; //no drug
    int hetype = g.he[heindex0].type;
    //int nexttype=-1;
    //if (g.he[heindex0].nextid!=-1) { nexttype=g.he[g.heidtoindex[g.he[heindex0].nextid]].type; }
    //if (hetype == 1 || hetype == 2) //|| nexttype == 1 || nexttype == 2 ) //

    //{
    //    std::cout << " why drug on other than 0 3 g.he[heindex0].type" << g.he[heindex0].type << endl;
    //std::exit(-1);
    //}
    double e1 = 0; //(g.gdrug-g.mudrug);

    //if (previd0 != -1)
    //{
    int previndex0 = g.heidtoindex[previd0];
    e1 += g.dimer_bend_energy(previndex0);
    e1 += g.find_dg(g.he[previndex0].type, hetype, 1);
    //std::cout<< "g.dimer_bend_energy(previndex0); " << g.dimer_bend_energy(previndex0)<<endl;
    /*}
        else
        {
            e1 += (g.gdrug[][]-g.mudrug);
        }*/

    //std::cout << "g.he[heindex0].din "  <<  g.he[heindex0].din <<endl;
    g.he[heindex0].din = 0;
    //std::cout << "try removal g.he[heindex0].din "  <<  g.he[heindex0].din <<endl;
    double e2 = 0;
    //if (previd0 != -1)
    //{
    //int previndex0 = g.heidtoindex[previd0];

    e2 += g.dimer_bend_energy(previndex0);
    e2 += g.find_dg(g.he[previndex0].type, hetype, 0);
    //std::cout<< "g.dimer_bend_energy(previndex0); " << g.dimer_bend_energy(previndex0)<<endl;
    //}
    //std::cout << "Energy to remove drug is " << e2 - e1 << " and should be 4.9" << endl;
    double crit = exp((-(e2 - e1)) / g.T);
    //std::cout << " de removal drug is " <<e2-e1<<endl;
    //std::cout << " 011 g.Nd is " <<g.Nd<<endl;
    if (gsl_rng_uniform(rg) < crit)
    {
        //std::cout << "drug removed from edge " << heindex0 <<endl;
        // std::cout<<"edgetype is " << hetype <<endl;

        //std::cout << "crit is" << crit<<endl;
        //std::cout << "drug removed" <<endl;
        g.Nd--;
        //std::cout << " 012 g.Nd is " <<g.Nd<<endl;
        return 1;
    }
    else
    {
        g.he[heindex0].din = 1;
        //std::cout << " did not remove drug " <<g.Nd<<endl;
        //std::cout << " 013 g.Nd is " <<g.Nd<<endl;

        //std::cout <<"g.he[g.heidtoindex[heid0)].din"<<g.he[g.heidtoindex[heid0)].din<<endl;
        return 0;
    }
}
bool MC::is_pendant_boundary_loop(System &g, int heid0)
{
    // True if the boundary loop starting at heid0 is an isolated pendant
    // trimer's own 3-edge loop (see attempt_remove_trimer_dimer): a closed
    // triangle where 2 of its 3 vertices are private (touch nothing else).
    // Used to keep moves that do vertex-splitting/merging surgery based on
    // a "doubleboundary" vertex (e.g. attempt_fission) from operating on a
    // pendant's shared vertex, where one of the two loops is not a normal,
    // well-connected shell fragment but a 2-vertex leaf.
    if (heid0 == -1)
    {
        return false;
    }
    int i0 = g.heidtoindex[heid0];
    int next1 = g.he[i0].nextid_boundary;
    if (next1 == -1)
    {
        return false;
    }
    int i1 = g.heidtoindex[next1];
    int next2 = g.he[i1].nextid_boundary;
    if (next2 == -1)
    {
        return false;
    }
    int i2 = g.heidtoindex[next2];
    if (g.he[i2].nextid_boundary != heid0)
    {
        return false; // not a 3-cycle
    }

    int vA = g.he[i0].vin;
    int vB = g.he[i1].vin;
    int vC = g.he[i2].vin;
    int privateCount = 0;
    if (g.v[g.vidtoindex[vA]].hein.size() == 2) privateCount++;
    if (g.v[g.vidtoindex[vB]].hein.size() == 2) privateCount++;
    if (g.v[g.vidtoindex[vC]].hein.size() == 2) privateCount++;
    return privateCount >= 2;
}

int MC::attempt_add_trimer_dimer(System &g)
{
    // A trimer of dimers -- one closed triangular face made of 3 dimer
    // edges -- is the smallest structure the half-edge mesh can represent
    // (every other move in this file requires an existing face to grow
    // from/shrink into). This move either nucleates one out of nothing
    // (when the system is empty), or attaches a new one to a single
    // existing vertex -- a "pendant" triangle connected to the rest of the
    // assembly by that one shared vertex, which is exactly the kind of
    // structure attempt_remove_trimer_dimer can take apart. Reverse move:
    // attempt_remove_trimer_dimer.

    // Draw a random type for each of the 3 new dimer edges. Like every
    // other add/remove pair in this file (attempt_add_monomer_dimer,
    // attempt_add_dimer's random type draw, etc.), this is NOT given a
    // matching 1/4-per-choice correction in the acceptance ratio below --
    // none of the existing moves that draw a random edge type do either
    // (grep every "crit =" in this file: the only extra factors are the
    // occasional plain 2, never a 4, 16, 64, ...). Matching that convention
    // here keeps this move on the same footing as the rest of the model.
    int etype0 = gsl_rng_uniform_int(rg, 4);
    int etype1 = gsl_rng_uniform_int(rg, 4);
    int etype2 = gsl_rng_uniform_int(rg, 4);

    int vidV = -1;    // the anchor vertex; -1 until we know whether it's reused or newly created
    int vindexV = -1; // stays -1 exactly when V is being created fresh (the Nv==0 case)
    double Vco[3] = {0, 0, 0};
    double nA[3], uA[3]; // local frame at the anchor: nA is "outward", uA the in-plane axis

    if (g.Nv == 0)
    {
        // Nucleating from nothing: no reference direction exists, so just
        // use the global axes. This reproduces the original bootstrap
        // geometry (and make_initial_triangle's) exactly.
        nA[0] = 1; nA[1] = 0; nA[2] = 0;
        uA[0] = 0; uA[1] = 1; uA[2] = 0;
    }
    else
    {
        // Attach to a uniformly random EXISTING vertex that isn't already
        // too highly coordinated to take on 2 more bonds (matches the
        // max-degree-6 convention used elsewhere, e.g.
        // attempt_add_monomer_dimer's "hein.size() < 6" checks: after
        // attaching, degree grows by exactly 2).
        //
        // Attaching to a vertex already on the assembly's boundary gives it
        // a second, independent boundary loop (the pendant's own open
        // back) -- a "doubleboundary" vertex. That's fine on its own; the
        // actual danger is attempt_fission, which treats ANY doubleboundary
        // vertex as a genuine pinch point in a partially-disassembled shell
        // and splits it assuming both halves are normal, well-connected
        // mesh fragments -- not true when one "half" is just the pendant's
        // 2 leaf vertices. That specific interaction is guarded directly in
        // attempt_fission (see is_pendant_boundary_loop) rather than by
        // restricting attachment here: requiring a fully interior anchor
        // was tried and rejected -- real interior vertices in a closed
        // patch have degree 5-6 to close the angular disk around them,
        // which is incompatible with the degree<=3 cap above, so combining
        // both requirements left virtually no eligible vertex in practice.
        vector<int> eligible;
        for (int vi = 0; vi < g.Nv; vi++)
        {
            if ((int)g.v[vi].hein.size() <= 3)
            {
                eligible.push_back(vi);
            }
        }
        if (eligible.empty())
        {
            return -1;
        }
        vindexV = eligible[gsl_rng_uniform_int(rg, eligible.size())];
        vidV = g.v[vindexV].vid;
        Vco[0] = g.v[vindexV].co[0];
        Vco[1] = g.v[vindexV].co[1];
        Vco[2] = g.v[vindexV].co[2];

        // Outward direction: away from the average position of the
        // vertex's actual bonded neighbors (found via hein -- vneigh here
        // means "nearby but NOT bonded", used only for overlap checks, not
        // mesh topology).
        double avg[3] = {0, 0, 0};
        int nn = (int)g.v[vindexV].hein.size();
        for (int k = 0; k < nn; k++)
        {
            int heid = g.v[vindexV].hein[k];
            int nvid = g.he[g.heidtoindex[heid]].vin;
            double *nco = g.v[g.vidtoindex[nvid]].co;
            avg[0] += nco[0];
            avg[1] += nco[1];
            avg[2] += nco[2];
        }
        double nlen = 0;
        if (nn > 0)
        {
            avg[0] /= nn; avg[1] /= nn; avg[2] /= nn;
            subvec(avg, Vco, nA); // nA = Vco - avg
            nlen = norm(nA);
        }
        if (nn == 0 || nlen < 1e-8)
        {
            nA[0] = 0; nA[1] = 0; nA[2] = 1; // degenerate/no-neighbor fallback
        }
        else
        {
            nA[0] /= nlen; nA[1] /= nlen; nA[2] /= nlen;
        }

        double helper[3] = {1, 0, 0};
        if (fabs(nA[0]) > 0.9)
        {
            helper[0] = 0; helper[1] = 1; helper[2] = 0;
        }
        cross(helper, nA, uA);
        double ulen = norm(uA);
        uA[0] /= ulen; uA[1] /= ulen; uA[2] /= ulen;
    }

    // Place the 3 corners on a unit triangle in the (nA, uA) plane anchored
    // at V -- the same reference geometry make_initial_triangle uses,
    // just expressed in a local frame instead of the global axes. V itself
    // is the first corner (local offset (0,0)).
    double pts[3][3];
    double localx = 0, localy = 0;
    for (int i = 0; i < 3; i++)
    {
        pts[i][0] = Vco[0] + localx * nA[0] + localy * uA[0];
        pts[i][1] = Vco[1] + localx * nA[1] + localy * uA[1];
        pts[i][2] = Vco[2] + localx * nA[2] + localy * uA[2];
        localx = cos(i * M_PI / 3.0);
        localy = sin(i * M_PI / 3.0);
    }

    // Reject if either of the 2 new vertices would land on top of existing
    // structure (nothing to check against in the Nv==0 case).
    if (vidV != -1)
    {
        if (g.check_overlap_centerv(pts[1]) < 0 || g.check_overlap_centerv(pts[2]) < 0)
        {
            return -1;
        }
    }

    if (vidV == -1)
    {
        g.add_vertex(pts[0]);
        vidV = g.v[g.Nv - 1].vid;
    }
    g.add_vertex(pts[1]);
    int vidB = g.v[g.Nv - 1].vid;
    g.add_vertex(pts[2]);
    int vidC = g.v[g.Nv - 1].vid;

    // Close the face with 3 new dimer edges. add_edge_type also creates the
    // opposite (currently unbound, boundary-facing) half-edge of each.
    int heid0 = g.Nhelast;
    g.add_edge_type(vidV, vidB, etype0);
    int heid1 = g.Nhelast;
    g.add_edge_type(vidB, vidC, etype1);
    int heid2 = g.Nhelast;
    g.add_edge_type(vidC, vidV, etype2);
    int Nlast = g.Nhelast;

    g.set_prev_next(heid0, heid2, heid1);
    g.set_prev_next(heid1, heid0, heid2);
    g.set_prev_next(heid2, heid1, heid0);

    for (int i = 0; i < 6; i++)
    {
        g.update_half_edge(Nlast - 6 + i);
    }

    // Elastic energy of the 3 new edges only. Their opposites are unbound,
    // so bend_energy is 0 for all of them regardless of what the rest of
    // the mesh looks like, and nothing about V's other, pre-existing edges
    // is touched by these brand-new half-edge ids -- so this incremental
    // sum is exactly equal to the full before/after energy difference (see
    // the matching note in attempt_remove_trimer_dimer), without having to
    // pay for a full g.compute_energy() over a potentially large mesh.
    // apo/holo states of the 3 new edges (before their stretch energy is evaluated)
    double conf_factor = 1;
    double dg_conf = propose_new_edge_states(g, {heid0, heid1, heid2}, conf_factor);
    double de = g.stretch_energy(g.heidtoindex[heid0]) + g.dimer_bend_energy(g.heidtoindex[heid0]);
    de += g.stretch_energy(g.heidtoindex[heid1]) + g.dimer_bend_energy(g.heidtoindex[heid1]);
    de += g.stretch_energy(g.heidtoindex[heid2]) + g.dimer_bend_energy(g.heidtoindex[heid2]);

    double gbb = g.find_gbb(etype0, etype1, etype2);
    double mu_sum = g.mu[etype0] + g.mu[etype1] + g.mu[etype2];
    de += gbb - mu_sum;
    de += dg_conf;

    // Metropolis criterion: dE is the full grand-potential change (elastic
    // energy of the new face, plus its binding free energy, minus the
    // chemical potential of the 3 dimers drawn from the bulk reservoir).
    double crit = exp(-de / g.T) * conf_factor;

    if (g.Test_assembly == 1)
    {
        crit = 1;
    }

    if (gsl_rng_uniform(rg) < crit)
    {
        // Give the new face's own open back a fresh, self-contained
        // boundary loop of its 3 edges. They must be linked in the
        // direction opposite to the front face's own traversal -- see the
        // derivation in attempt_remove_trimer_dimer's header comment.
        int op0 = g.he[g.heidtoindex[heid0]].opid;
        int op1 = g.he[g.heidtoindex[heid1]].opid;
        int op2 = g.he[g.heidtoindex[heid2]].opid;
        int bi = g.Nboundarylast;
        g.he[g.heidtoindex[op0]].boundary_index = bi;
        g.he[g.heidtoindex[op1]].boundary_index = bi;
        g.he[g.heidtoindex[op2]].boundary_index = bi;
        g.set_prev_next_boundary(op0, op2);
        g.set_prev_next_boundary(op2, op1);
        g.set_prev_next_boundary(op1, op0);
        if (vindexV == -1)
        {
            // Nucleating from nothing: Nboundary's "empty" baseline is 1
            // (System::initialize()'s default, also what
            // attempt_remove_trimer_dimer's full-dissolve path restores),
            // not 0, so set it directly here rather than incrementing.
            g.Nboundary = 1;
        }
        else
        {
            g.Nboundary++;
        }
        g.Nboundarylast++;

        g.update_index();
        g.update_boundary();
        g.update_neigh_vertex(vidV);
        g.update_neigh_vertex(vidB);
        g.update_neigh_vertex(vidC);

        std::cout << (vindexV == -1 ? "trimer of dimers nucleated!" : "pendant trimer of dimers attached!") << endl;
        return 1;
    }

    // Rejected: undo. delete_edge requires an already-unbound half-edge, so
    // pass the opposite (id+1) of each front edge we just linked; delete in
    // descending id/vid order so heidtoindex/vidtoindex stay valid for
    // entries not yet processed (erase() shifts every later vector entry
    // down by however many are removed).
    g.delete_edge(heid2 + 1);
    g.delete_edge(heid1 + 1);
    g.delete_edge(heid0 + 1);
    g.delete_vertex(vidC);
    g.delete_vertex(vidB);
    if (vindexV == -1)
    {
        // V was created fresh for this attempt (the nucleate-from-nothing
        // case); undo it too. If V was an existing vertex we attached to,
        // it must be left untouched.
        g.delete_vertex(vidV);
    }
    g.update_index();
    g.update_boundary();

    return -1;
}

int MC::attempt_remove_trimer_dimer(System &g)
{
    // Reverse of attempt_add_trimer_dimer. Looks for any closed triangular
    // face whose 3 edges are not shared with any other face (i.e. each
    // edge's opposite is still a plain, unbound boundary half-edge -- this
    // face doesn't have a neighboring face fused onto one of its own
    // edges), and which is either:
    //   (a) the entire system (all 3 vertices touch nothing else) -- the
    //       reverse of nucleating from nothing, or
    //   (b) a "pendant" attached to the rest of the assembly by exactly one
    //       shared vertex (the other 2 vertices touch nothing else) -- the
    //       reverse of attaching to an existing vertex.
    // A candidate whose vertices are shared with the rest of the assembly
    // by 2 or 3 of its corners is not handled (out of scope; such a face is
    // an ordinary internal part of a bigger shell, not a pendant trimer).

    struct Candidate
    {
        int h0, h1, h2; // heindex of the 3 front edges, in cyclic order
        bool isolated;  // true: case (a); false: case (b), a pendant
        int sharedVid;  // valid only when !isolated
    };
    vector<Candidate> candidates;

    for (int i = 0; i < g.Nhe; i++)
    {
        if (g.he[i].nextid == -1)
        {
            continue; // not part of a closed face
        }
        int i1 = g.heidtoindex[g.he[i].nextid];
        int i2 = g.heidtoindex[g.he[i1].nextid];
        if (g.he[i2].nextid != g.he[i].id)
        {
            continue; // not a 3-cycle (larger face, or malformed)
        }
        if (!(i <= i1 && i <= i2))
        {
            continue; // already counted starting from another edge of this same face
        }
        if (!(g.is_boundary(g.he[i].opid) > 0 && g.is_boundary(g.he[i1].opid) > 0 && g.is_boundary(g.he[i2].opid) > 0))
        {
            continue; // shares an edge with a neighboring face -- not an isolated trimer
        }

        int vA = g.he[i].vin;
        int vB = g.he[i1].vin;
        int vC = g.he[i2].vin;
        bool privA = g.v[g.vidtoindex[vA]].hein.size() == 2;
        bool privB = g.v[g.vidtoindex[vB]].hein.size() == 2;
        bool privC = g.v[g.vidtoindex[vC]].hein.size() == 2;
        int privateCount = (privA ? 1 : 0) + (privB ? 1 : 0) + (privC ? 1 : 0);

        Candidate c;
        c.h0 = i; c.h1 = i1; c.h2 = i2;
        if (privateCount == 3)
        {
            if (g.Nv != 3 || g.Nhe != 6)
            {
                continue; // an isolated component coexisting with other structure -- unsupported
            }
            c.isolated = true;
            c.sharedVid = -1;
            candidates.push_back(c);
        }
        else if (privateCount == 2)
        {
            int sharedVid = !privA ? vA : (!privB ? vB : vC);
            int sharedDeg = (int)g.v[g.vidtoindex[sharedVid]].hein.size();
            // Removing the pendant drops the shared vertex's degree by 2;
            // requiring >=4 here keeps it >=2 afterward (a vertex needs at
            // least 2 edges to have a well-defined corner), and matches
            // attempt_add_trimer_dimer's own eligibility filter
            // (hein.size()<=3 before attaching, so degree<=5 after), so
            // every state this move can reach was one attempt_add_trimer_dimer
            // could have produced, and vice versa.
            if (sharedDeg < 4)
            {
                continue;
            }
            c.isolated = false;
            c.sharedVid = sharedVid;
            candidates.push_back(c);
        }
        // else: 0 or 1 private vertices -- an ordinary face shared with the
        // rest of the assembly by 2 or 3 corners; not handled by this move.
    }

    if (candidates.empty())
    {
        return -1;
    }
    Candidate c = candidates[gsl_rng_uniform_int(rg, candidates.size())];
    int heindex0 = c.h0, heindex1 = c.h1, heindex2 = c.h2;

    int etype0 = g.he[heindex0].type;
    int etype1 = g.he[heindex1].type;
    int etype2 = g.he[heindex2].type;

    // Same incremental accounting as attempt_add_trimer_dimer: these 3
    // edges are isolated (opposites unbound), so removing them can only
    // change the energy by exactly their own stretch/dimer_bend
    // contributions -- nothing else in the mesh (including whatever else
    // touches the shared vertex, if any) depends on these specific
    // half-edge ids.
    double de = -(g.stretch_energy(heindex0) + g.dimer_bend_energy(heindex0));
    de -= g.stretch_energy(heindex1) + g.dimer_bend_energy(heindex1);
    de -= g.stretch_energy(heindex2) + g.dimer_bend_energy(heindex2);

    double gbb = g.find_gbb(etype0, etype1, etype2);
    double mu_sum = g.mu[etype0] + g.mu[etype1] + g.mu[etype2];
    de += -gbb + mu_sum; // de = -de_add for this same triangle
    de -= conf_free_energy(g, {g.he[heindex0].id, g.he[heindex1].id, g.he[heindex2].id});

    double crit = exp(-de / g.T);

    if (g.Test_assembly == 1)
    {
        crit = 1;
    }

    if (gsl_rng_uniform(rg) < crit)
    {
        int vid0 = g.he[heindex0].vin;
        int vid1 = g.he[heindex1].vin;
        int vid2 = g.he[heindex2].vin;

        // delete_edge requires a half-edge that is already unbound
        // (is_boundary()>0); the 3 front edges are bound to each other, so
        // pass their (already-unbound) opposite half-edges instead --
        // delete_edge removes both members of the pair together.
        int hids[3] = {g.he[heindex0].opid, g.he[heindex1].opid, g.he[heindex2].opid};
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2 - i; j++)
                if (hids[j] < hids[j + 1])
                {
                    int tmp = hids[j];
                    hids[j] = hids[j + 1];
                    hids[j + 1] = tmp;
                }
        // For the pendant case, work out how the boundary chain needs to be
        // spliced once these 3 edges are gone -- must be done now, using
        // heindex0/1/2 (and heidtoindex) while they're still valid, since
        // delete_edge's erase() calls below leave heidtoindex stale for
        // every surviving edge until the update_index() call further down.
        int opEnter = -1, opLeave = -1; // opposite edges entering/leaving c.sharedVid
        int beforePendant = -1, afterPendant = -1;
        bool selfContained = true;
        // On a boundary half-edge, nextid/previd (when not -1) don't mirror
        // the geometric perimeter-adjacency chain -- they record a real
        // lateral dimer-dimer bond to the immediate neighbor on that side
        // (see is_bond_in_boundary/is_bond_out_boundary: nextid!=-1 means
        // "laterally bonded on my next side"), which is why
        // update_boundary()'s validation requires nextid_boundary==nextid
        // whenever nextid!=-1 -- a lateral bond partner must also be the
        // geometric neighbor. If beforePendant/afterPendant were laterally
        // bonded to one of the pendant's own edges (opLeave/opEnter), that
        // bond simply ceases to exist once the pendant is gone -- it must
        // be cleared (like attempt_remove_monomer_dimer does for the edges
        // it detaches), not pointed at each other; beforePendant and
        // afterPendant were never bonded to one another.
        bool beforeChained = false, afterChained = false;
        if (!c.isolated)
        {
            for (int k = 0; k < 3; k++)
            {
                int opidx = g.heidtoindex[hids[k]];
                if (g.he[opidx].vout == c.sharedVid) opEnter = hids[k];
                else if (g.he[opidx].vin == c.sharedVid) opLeave = hids[k];
            }
            beforePendant = g.he[g.heidtoindex[opLeave]].previd_boundary;
            afterPendant = g.he[g.heidtoindex[opEnter]].nextid_boundary;
            selfContained = (beforePendant == opEnter); // equivalently afterPendant == opLeave
            if (!selfContained)
            {
                beforeChained = (g.he[g.heidtoindex[beforePendant]].nextid == opLeave);
                afterChained = (g.he[g.heidtoindex[afterPendant]].previd == opEnter);
            }
        }

        // delete in descending id order (see attempt_add_trimer_dimer's undo path)
        g.delete_edge(hids[0]);
        g.delete_edge(hids[1]);
        g.delete_edge(hids[2]);

        if (c.isolated)
        {
            int vids[3] = {vid0, vid1, vid2};
            for (int i = 0; i < 2; i++)
                for (int j = 0; j < 2 - i; j++)
                    if (vids[j] < vids[j + 1])
                    {
                        int tmp = vids[j];
                        vids[j] = vids[j + 1];
                        vids[j + 1] = tmp;
                    }

            // See the pendant branch below for why: other, unrelated
            // vertices nearby (this component is topologically isolated,
            // but not necessarily far away in space) may have these 3
            // vertices cached in their own vneigh lists.
            vector<int> vecupdate;
            for (int k = 0; k < 3; k++)
            {
                int vindexk = g.vidtoindex[vids[k]];
                for (vector<int>::iterator it = g.v[vindexk].vneigh.begin(); it != g.v[vindexk].vneigh.end(); ++it)
                {
                    vecupdate.push_back(*it);
                }
            }

            g.delete_vertex(vids[0]);
            g.delete_vertex(vids[1]);
            g.delete_vertex(vids[2]);

            g.update_index();
            g.update_boundary();
            g.Nboundary = 1;
            g.Nboundarylast = 0;
            for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
            {
                if (*it != vids[0] && *it != vids[1] && *it != vids[2])
                {
                    g.update_neigh_vertex(*it);
                }
            }
            std::cout << "trimer of dimers dissolved!" << endl;
        }
        else
        {
            int privateVids[2];
            int pcount = 0;
            if (vid0 != c.sharedVid) privateVids[pcount++] = vid0;
            if (vid1 != c.sharedVid) privateVids[pcount++] = vid1;
            if (vid2 != c.sharedVid) privateVids[pcount++] = vid2;
            if (privateVids[0] < privateVids[1])
            {
                int tmp = privateVids[0];
                privateVids[0] = privateVids[1];
                privateVids[1] = tmp;
            }

            // A pendant created by attempt_add_trimer_dimer always gets its
            // own fresh, self-contained boundary loop. But a pendant that
            // arises naturally during disassembly (edge-by-edge removal
            // from a larger shell) is often just a 3-edge *spur* within the
            // same larger loop as the rest of the assembly, not a separate
            // loop -- the loop enters the pendant through one of the shared
            // vertex's two boundary edges and leaves through the other,
            // then continues on into the main structure. opEnter/opLeave/
            // beforePendant/afterPendant/selfContained (computed above,
            // before the delete_edge calls, while heindex0/1/2 and
            // heidtoindex were still valid for these ids) tell the two
            // cases apart; in the spur case we splice the chain directly
            // around the gap this removal leaves -- otherwise the edges
            // flanking the pendant are left with a dangling
            // nextid_boundary/previd_boundary reference to a half-edge that
            // no longer exists (reproduced via test_mod_salt_disassemble.in:
            // force-removing a real, naturally-arising pendant hit exactly
            // this and crashed with "error in boundary index").

            // Other, unrelated vertices nearby may have these 2 private
            // vertices cached in their own vneigh ("nearby but not bonded")
            // lists. Deleting them without refreshing those lists leaves
            // dangling ids that check_overlap_g can only detect, not fully
            // self-heal (matches the vecupdate pattern used by
            // attempt_wedge_fusion and others for the same reason).
            vector<int> vecupdate;
            for (int k = 0; k < 2; k++)
            {
                int pvindex = g.vidtoindex[privateVids[k]];
                for (vector<int>::iterator it = g.v[pvindex].vneigh.begin(); it != g.v[pvindex].vneigh.end(); ++it)
                {
                    vecupdate.push_back(*it);
                }
            }

            g.delete_vertex(privateVids[0]);
            g.delete_vertex(privateVids[1]);

            g.update_index();
            if (selfContained)
            {
                g.Nboundary--; // the pendant's own 3-edge boundary loop is gone with it
            }
            else
            {
                // Splice the loop back together around the now-deleted
                // pendant before validating -- the loop itself survives,
                // just 3 edges shorter, so Nboundary is unchanged.
                g.set_prev_next_boundary(beforePendant, afterPendant);
                // Clear any stale lateral-bond reference into the
                // now-deleted pendant (see the comment above
                // beforeChained/afterChained) -- otherwise it's left
                // pointing at a deleted half-edge.
                if (beforeChained)
                {
                    g.he[g.heidtoindex[beforePendant]].nextid = -1;
                }
                if (afterChained)
                {
                    g.he[g.heidtoindex[afterPendant]].previd = -1;
                }
            }
            g.update_boundary();
            g.update_neigh_vertex(c.sharedVid);
            for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
            {
                if (*it != privateVids[0] && *it != privateVids[1])
                {
                    g.update_neigh_vertex(*it);
                }
            }
            std::cout << "pendant trimer of dimers dissolved!" << endl;
        }

        return 1;
    }

    return -1;
}

int MC::fresh_boundary_index(System &g)
{
    // g.Nboundarylast is NOT a reliable "next unused boundary_index"
    // counter across the whole codebase -- it's initialized to 0
    // (System::initialize()) and only ever incremented by the handful of
    // functions (attempt_add_trimer_dimer, and this file's own bridge
    // moves) that explicitly maintain it. Ordinary growth via
    // make_initial_triangle/attempt_add_monomer_dimer never touches it, so
    // on an otherwise normal structure it can still read 0 even though
    // boundary_index 0 is already the existing loop's index -- confirmed
    // directly: attempt_add_monomer_bridge's split case handed out
    // g.Nboundarylast as a "fresh" index that collided with the original
    // loop's own index 0, corrupting the boundary chain. Scan for the
    // actual maximum boundary_index in use instead of trusting the
    // counter.
    int maxBidx = -1;
    for (int i = 0; i < g.Nhe; i++)
    {
        if (g.he[i].boundary_index > maxBidx)
        {
            maxBidx = g.he[i].boundary_index;
        }
    }
    return maxBidx + 1;
}

int MC::attempt_add_monomer_bridge(System &g)
{
    // Reverse of attempt_remove_monomer_bridge. Attaches a brand-new vertex
    // V to 2 EXISTING, distinct vertices A and B via 2 plain dimer edges --
    // no closing edge, no face on either side of either new edge (unlike
    // attempt_add_trimer_dimer, which always closes a full triangle). A and
    // B are drawn from each other's vneigh (spatially close but not
    // topologically bonded), matching the geometric precondition
    // attempt_fusion uses for its own candidate search.
    //
    // Splicing V in requires "opening up" one existing boundary passage at
    // A and one at B and cross-threading the 2 new edges through them --
    // this is the exact reverse of attempt_remove_monomer_bridge's cross
    // splice (see that function's header comment), verified by construction
    // from the same real structure (test_mod_salt_disassemble.in) that
    // motivated this move: reintroducing a bridge into the merged 12-edge
    // loop that remove produced there needs precisely this cross-threading
    // to reproduce the original 2 separate 8-edge loops.
    if (g.Nv < 2)
    {
        return -1;
    }

    vector<int> eligible;
    for (int vi = 0; vi < g.Nv; vi++)
    {
        if ((int)g.v[vi].hein.size() <= 5 && g.v[vi].heboundaryoutid != -1)
        {
            eligible.push_back(vi);
        }
    }
    if (eligible.empty())
    {
        return -1;
    }
    int vindexA = eligible[gsl_rng_uniform_int(rg, eligible.size())];
    int vidA = g.v[vindexA].vid;

    if (g.v[vindexA].vneigh.size() == 0)
    {
        return -1;
    }
    vector<int> bcandidates;
    for (vector<int>::iterator it = g.v[vindexA].vneigh.begin(); it != g.v[vindexA].vneigh.end(); ++it)
    {
        int vidBcand = *it;
        int vindexBcand = g.vidtoindex[vidBcand];
        if (vidBcand == vidA)
        {
            continue;
        }
        if ((int)g.v[vindexBcand].hein.size() > 5 || g.v[vindexBcand].heboundaryoutid == -1)
        {
            continue;
        }
        if (g.connected(vidA, vidBcand) > 0)
        {
            continue; // already directly bonded -- not a bridge candidate
        }
        bcandidates.push_back(vidBcand);
    }
    if (bcandidates.empty())
    {
        return -1;
    }
    int vidB = bcandidates[gsl_rng_uniform_int(rg, bcandidates.size())];
    int vindexB = g.vidtoindex[vidB];

    // The existing gap at A: Q1 is A's own outgoing boundary edge
    // (Q1.vin==A), P1 is whatever currently precedes it. Likewise at B.
    int Q1 = g.v[vindexA].heboundaryoutid;
    int P1 = g.he[g.heidtoindex[Q1]].previd_boundary;
    int Q2 = g.v[vindexB].heboundaryoutid;
    int P2 = g.he[g.heidtoindex[Q2]].previd_boundary;
    if (P1 == -1 || Q1 == -1 || P2 == -1 || Q2 == -1)
    {
        return -1;
    }
    // A and B sharing a gap (e.g. adjacent on the same tiny loop) would
    // make P1==Q2 or P2==Q1 etc. after insertion nonsensical; reject rather
    // than risk it -- genuinely rare given A,B are required to not already
    // be connected.
    if (P1 == Q2 || P2 == Q1 || Q1 == Q2 || P1 == P2)
    {
        return -1;
    }
    bool wereSameLoop = (g.he[g.heidtoindex[P1]].boundary_index == g.he[g.heidtoindex[P2]].boundary_index);

    int etypeA = gsl_rng_uniform_int(rg, 4);
    int etypeB = gsl_rng_uniform_int(rg, 4);

    double Aco[3] = {g.v[vindexA].co[0], g.v[vindexA].co[1], g.v[vindexA].co[2]};
    double Bco[3] = {g.v[vindexB].co[0], g.v[vindexB].co[1], g.v[vindexB].co[2]};
    double Vco[3];
    centvec(Aco, Bco, Vco); // midpoint -- see attempt_fusion's identical placement choice

    if (g.check_overlap_centerv(Vco) < 0)
    {
        return -1;
    }

    g.add_vertex(Vco);
    int vidV = g.v[g.Nv - 1].vid;

    int enterA = g.Nhelast;
    g.add_edge_type(vidA, vidV, etypeA); // front: A->V; opposite (leaveA: V->A) created too
    int leaveA = g.he[g.heidtoindex[enterA]].opid;
    int enterB = g.Nhelast;
    g.add_edge_type(vidB, vidV, etypeB); // front: B->V; opposite (leaveB: V->B) created too
    int leaveB = g.he[g.heidtoindex[enterB]].opid;

    for (int i = 0; i < 4; i++)
    {
        g.update_half_edge(g.Nhelast - 4 + i);
    }

    // P1/Q1 (and separately P2/Q2) may already be laterally bonded to EACH
    // OTHER -- P1.nextid==Q1, a real bending-energy relationship mirrored
    // alongside P1.nextid_boundary==Q1 (see the note in
    // attempt_remove_monomer_dimer). Splicing V in between breaks that
    // adjacency (V now physically sits where the bond was), so its
    // contribution must be included here, and the mirror itself cleared
    // once the move is accepted (below) -- update_boundary() validates
    // nextid_boundary==nextid whenever nextid!=-1, and this reproducibly
    // crashed on a real stress run otherwise.
    bool gap1WasBonded = (g.he[g.heidtoindex[P1]].nextid == Q1);
    bool gap2WasBonded = (g.he[g.heidtoindex[P2]].nextid == Q2);
    double gapBondEnergy = 0;
    if (gap1WasBonded)
    {
        gapBondEnergy += g.dimer_bend_energy(g.heidtoindex[P1]);
        gapBondEnergy += g.find_dg(g.he[g.heidtoindex[P1]].type, g.he[g.heidtoindex[Q1]].type, g.he[g.heidtoindex[Q1]].din);
    }
    if (gap2WasBonded)
    {
        gapBondEnergy += g.dimer_bend_energy(g.heidtoindex[P2]);
        gapBondEnergy += g.find_dg(g.he[g.heidtoindex[P2]].type, g.he[g.heidtoindex[Q2]].type, g.he[g.heidtoindex[Q2]].din);
    }

    // Same incremental-accounting reasoning as attempt_add_trimer_dimer:
    // these 2 new edges are isolated (their opposites are freshly created
    // and fully unbound), so nothing else about the rest of the mesh
    // depends on these specific new half-edge ids.
    // apo/holo states of the 2 new edges (before their stretch energy is evaluated)
    double conf_factor = 1;
    double dg_conf = propose_new_edge_states(g, {enterA, enterB}, conf_factor);
    double de = g.stretch_energy(g.heidtoindex[enterA]) + g.dimer_bend_energy(g.heidtoindex[enterA]);
    de += g.stretch_energy(g.heidtoindex[enterB]) + g.dimer_bend_energy(g.heidtoindex[enterB]);
    de += gapBondEnergy; // lost when P1-Q1 / P2-Q2's own bond is broken by this insertion
    double mu_sum = g.mu[etypeA] + g.mu[etypeB];
    de -= mu_sum; // no other gbb term: the 2 new bonds don't bind to each other
    de += dg_conf;

    double crit = exp(-de / g.T) * conf_factor;

    if (g.Test_assembly == 1)
    {
        crit = 1;
    }

    if (!(gsl_rng_uniform(rg) < crit))
    {
        // Rejected: undo. delete_edge needs an unbound half-edge; the
        // opposites (leaveA/leaveB) qualify. Delete in descending id order.
        int undoids[2] = {leaveA, leaveB};
        if (undoids[0] < undoids[1])
        {
            int tmp = undoids[0];
            undoids[0] = undoids[1];
            undoids[1] = tmp;
        }
        g.delete_edge(undoids[0]);
        g.delete_edge(undoids[1]);
        g.delete_vertex(vidV);
        g.update_index();
        return -1;
    }

    // set_prev_next_boundary asserts the 2 edges it links already share one
    // boundary_index, so relabel first using each gap's own still-intact
    // ORIGINAL chain (nothing spliced yet), then splice. Two mutually
    // exclusive cases, decided by wereSameLoop (captured above from the
    // ORIGINAL P1/P2 indices, before any of this):
    //  - Same original loop: this bridge PINCHES it into 2. The original
    //    loop is P1->Q1->[chainA]->P2->Q2->[chainB]->P1. Walking forward
    //    from Q2 (its own original nextid_boundary chain) reaches P1
    //    directly via chainB, without passing P2/Q1 -- that whole stretch
    //    becomes 1 resulting loop together with P1/enterA/leaveB, and
    //    stays at bi (P1's own index, already correct). Walking forward
    //    from Q1 reaches P2 directly via chainA -- that stretch becomes
    //    the OTHER resulting loop together with P2/enterB/leaveA, and
    //    needs a fresh index (P2 currently still carries bi too, since it
    //    was the same loop).
    //  - Different original loops: this bridge MERGES them. Walking
    //    forward from Q2 reaches P2 (closing loop Y on its own, since nothing
    //    of loop X lies on this stretch) -- relabel that whole stretch to
    //    bi so it joins gap1's (loop X's) index, matching P1.
    int bi = g.he[g.heidtoindex[P1]].boundary_index;
    g.he[g.heidtoindex[enterA]].boundary_index = bi;
    g.he[g.heidtoindex[leaveB]].boundary_index = bi;

    if (wereSameLoop)
    {
        int freshBidx = fresh_boundary_index(g);
        int wi = g.heidtoindex[Q2];
        for (int step = 0; step <= g.Nhe; step++)
        {
            g.he[wi].boundary_index = bi;
            if (g.he[wi].id == P1)
            {
                break;
            }
            wi = g.heidtoindex[g.he[wi].nextid_boundary];
        }
        wi = g.heidtoindex[Q1];
        for (int step = 0; step <= g.Nhe; step++)
        {
            g.he[wi].boundary_index = freshBidx;
            if (g.he[wi].id == P2)
            {
                break;
            }
            wi = g.heidtoindex[g.he[wi].nextid_boundary];
        }
        g.he[g.heidtoindex[enterB]].boundary_index = freshBidx;
        g.he[g.heidtoindex[leaveA]].boundary_index = freshBidx;
        g.Nboundary++;
    }
    else
    {
        int wi = g.heidtoindex[Q2];
        for (int step = 0; step <= g.Nhe; step++)
        {
            g.he[wi].boundary_index = bi;
            if (g.he[wi].id == P2)
            {
                break;
            }
            wi = g.heidtoindex[g.he[wi].nextid_boundary];
        }
        g.he[g.heidtoindex[enterB]].boundary_index = bi;
        g.he[g.heidtoindex[leaveA]].boundary_index = bi;
        g.Nboundary--;
    }

    // Clear the P1-Q1 / P2-Q2 lateral-bond mirrors detected above (gapBondEnergy)
    // now that the move is accepted -- V physically sits between them now.
    if (gap1WasBonded)
    {
        g.he[g.heidtoindex[P1]].nextid = -1;
    }
    if (g.he[g.heidtoindex[Q1]].previd == P1)
    {
        g.he[g.heidtoindex[Q1]].previd = -1;
    }
    if (gap2WasBonded)
    {
        g.he[g.heidtoindex[P2]].nextid = -1;
    }
    if (g.he[g.heidtoindex[Q2]].previd == P2)
    {
        g.he[g.heidtoindex[Q2]].previd = -1;
    }

    // Now every edge involved has a consistent index -- safe to splice.
    g.set_prev_next_boundary(P1, enterA);
    g.set_prev_next_boundary(enterA, leaveB);
    g.set_prev_next_boundary(leaveB, Q2);
    g.set_prev_next_boundary(P2, enterB);
    g.set_prev_next_boundary(enterB, leaveA);
    g.set_prev_next_boundary(leaveA, Q1);

    g.update_index();
    g.update_boundary();
    g.update_neigh_vertex(vidA);
    g.update_neigh_vertex(vidB);
    g.update_neigh_vertex(vidV);

    std::cout << "bridge monomer attached!" << endl;
    return 1;
}

int MC::attempt_remove_monomer_bridge(System &g)
{
    // Reverse of attempt_add_monomer_bridge. Looks for a degree-2 vertex
    // whose 2 bonds are BOTH fully free-standing on BOTH sides (is_boundary
    // true for the bond itself AND its opposite) -- unlike every other
    // removal move in this file, which requires at least one adjacent
    // triangular face to anchor its energy/placement calculations on. A
    // bridge like this arises simply from ordinary disassembly: whatever
    // faces used to be adjacent to these 2 bonds were already stripped away
    // by earlier monomer/dimer/trimer removals, leaving a vertex connected
    // to the rest of the structure by 2 plain bonds and nothing else.
    //
    // Both of the vertex's bonds being fully free-standing on both sides
    // means the vertex is necessarily doubleboundary (it has 2 separate
    // enter/leave passages, not 1) -- confirmed on a real stuck structure
    // (test_mod_salt_disassemble.in) where the boundary chain visited it
    // via 2 independent passages. Removing it therefore needs a CROSS
    // splice -- passage 1's "before" edge reconnects to passage 2's
    // "after" edge, and vice versa -- not a same-passage splice (verified
    // directly: same-passage reconnection fails the vout==vin continuity
    // set_prev_next_boundary requires, cross reconnection satisfies it).
    // Which specific pairing is the valid one is determined at runtime
    // below rather than assumed, since it depends on which of the 2
    // passages is "passage 1" vs "passage 2" for this particular vertex.
    struct Candidate
    {
        int vid;
        int enter1, enter2; // the vertex's 2 hein edges
    };
    vector<Candidate> candidates;

    for (int vi = 0; vi < g.Nv; vi++)
    {
        if (g.v[vi].hein.size() != 2)
        {
            continue;
        }
        int e1 = g.v[vi].hein[0];
        int e2 = g.v[vi].hein[1];
        int e1idx = g.heidtoindex[e1];
        int e2idx = g.heidtoindex[e2];
        // "No face on either side of either bond": is_boundary requires
        // only ONE of nextid/previd to be -1, which is all that's needed
        // here. It does NOT require the other of the pair to be -1 too --
        // that field commonly carries a real lateral bending-energy
        // relationship to a neighboring boundary edge (see the note in
        // attempt_remove_monomer_dimer), which is not the same thing as a
        // face and doesn't disqualify this candidate; it's handled by
        // vertex_energy(vid0) below and the reference-clearing after
        // deletion.
        if (!(g.is_boundary(e1) > 0 && g.is_boundary(g.he[e1idx].opid) > 0))
        {
            continue;
        }
        if (!(g.is_boundary(e2) > 0 && g.is_boundary(g.he[e2idx].opid) > 0))
        {
            continue;
        }
        Candidate c;
        c.vid = g.v[vi].vid;
        c.enter1 = e1;
        c.enter2 = e2;
        candidates.push_back(c);
    }

    if (candidates.empty())
    {
        return -1;
    }
    Candidate c = candidates[gsl_rng_uniform_int(rg, candidates.size())];

    int vid0 = c.vid;
    int e1idx = g.heidtoindex[c.enter1];
    int e2idx = g.heidtoindex[c.enter2];
    int etype1 = g.he[e1idx].type;
    int etype2 = g.he[e2idx].type;

    // vertex_energy(vid0) sums the stretch energy of these 2 edges, plus
    // (via its own is_boundary(opid)>0 branch) the dimer_bend_energy of
    // whichever of enter1/enter2's opposites carry a real lateral bond to
    // an external edge -- exactly the energy that disappears when this
    // vertex and its 2 bonds are removed. Nothing else in the mesh depends
    // on these 2 specific half-edge ids.
    double de = -g.vertex_energy(vid0);
    double mu_sum = g.mu[etype1] + g.mu[etype2];
    de += mu_sum; // no gbb term: the 2 bonds don't bind to each other
    de -= conf_free_energy(g, {c.enter1, c.enter2});

    double crit = exp(-de / g.T);

    if (g.Test_assembly == 1)
    {
        crit = 1;
    }

    if (!(gsl_rng_uniform(rg) < crit))
    {
        return -1;
    }

    // Any of this vertex's 4 half-edges (enter1, enter2, and their
    // opposites) may itself carry a real lateral bending-energy
    // relationship to an EXTERNAL edge via the plain nextid/previd fields
    // (already included in vertex_energy(vid0) above -- see the note in
    // attempt_remove_monomer_dimer). Capture them now, before deletion,
    // so the external partner's own stale reference back here can be
    // cleared afterward (same pattern as attempt_remove_monomer_dimer's
    // heid0_selfnext/heid0_selfprev).
    int op1 = g.he[e1idx].opid;
    int op2 = g.he[e2idx].opid;
    int watchIds[4] = {c.enter1, c.enter2, op1, op2};
    int selfNext[4], selfPrev[4];
    for (int k = 0; k < 4; k++)
    {
        int idxk = g.heidtoindex[watchIds[k]];
        selfNext[k] = g.he[idxk].nextid;
        selfPrev[k] = g.he[idxk].previd;
    }

    // Work out each bond's splice target before deleting anything (heidtoindex
    // goes stale for survivors after delete_edge's erase() calls, same
    // reason attempt_remove_trimer_dimer's splice prep runs before its own
    // deletes).
    int leave1 = g.he[e1idx].nextid_boundary;
    int leave2 = g.he[e2idx].nextid_boundary;
    int before1 = g.he[e1idx].previd_boundary;
    int after1 = g.he[g.heidtoindex[leave1]].nextid_boundary;
    int before2 = g.he[e2idx].previd_boundary;
    int after2 = g.he[g.heidtoindex[leave2]].nextid_boundary;

    // Degenerate case: before/after pointing back into the 4 edges being
    // deleted (enter1/enter2/leave1/leave2) means this "bridge" is actually
    // the entire remaining boundary -- e.g. Nv==3, nothing left to splice
    // onto. Out of scope for this move; reject rather than risk a bad splice.
    int deleted[4] = {c.enter1, c.enter2, leave1, leave2};
    for (int k = 0; k < 4; k++)
    {
        if (before1 == deleted[k] || after1 == deleted[k] || before2 == deleted[k] || after2 == deleted[k])
        {
            return -1;
        }
    }

    // Determine the valid (cross, per the header comment) pairing from the
    // actual vout/vin values -- don't assume which passage is which.
    int before1vout = g.he[g.heidtoindex[before1]].vout;
    int before2vout = g.he[g.heidtoindex[before2]].vout;
    int after1vin = g.he[g.heidtoindex[after1]].vin;
    int after2vin = g.he[g.heidtoindex[after2]].vin;
    int spliceA_before, spliceA_after, spliceB_before, spliceB_after;
    if (before1vout == after2vin && before2vout == after1vin)
    {
        spliceA_before = before1; spliceA_after = after2;
        spliceB_before = before2; spliceB_after = after1;
    }
    else if (before1vout == after1vin && before2vout == after2vin)
    {
        spliceA_before = before1; spliceA_after = after1;
        spliceB_before = before2; spliceB_after = after2;
    }
    else
    {
        // Shouldn't happen for a genuine bridge candidate, but bail out
        // safely rather than risk splicing edges that don't actually meet.
        return -1;
    }
    int bidxBefore1 = g.he[g.heidtoindex[before1]].boundary_index;
    int bidxBefore2 = g.he[g.heidtoindex[before2]].boundary_index;
    bool wereSameLoop = (bidxBefore1 == bidxBefore2);

    vector<int> vecupdate;
    int vindex0 = g.vidtoindex[vid0];
    for (vector<int>::iterator it = g.v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
    {
        vecupdate.push_back(*it);
    }

    // delete_edge requires an already-unbound half-edge; enter1/enter2 (and
    // their opposites) are all fully unbound here, so either id of each
    // pair works. Delete in descending id order (see attempt_add_trimer_dimer's
    // undo path) so heidtoindex/vidtoindex stay valid for entries not yet
    // processed.
    int hids[2] = {c.enter1, c.enter2};
    if (hids[0] < hids[1])
    {
        int tmp = hids[0];
        hids[0] = hids[1];
        hids[1] = tmp;
    }
    g.delete_edge(hids[0]);
    g.delete_edge(hids[1]);
    g.delete_vertex(vid0);

    g.update_index();

    // All 4 watched half-edges are gone now; clear any external partner's
    // stale reference back to them (see the capture above).
    for (int k = 0; k < 4; k++)
    {
        if (selfNext[k] != -1)
        {
            g.he[g.heidtoindex[selfNext[k]]].previd = -1;
        }
        if (selfPrev[k] != -1)
        {
            g.he[g.heidtoindex[selfPrev[k]]].nextid = -1;
        }
    }

    // set_prev_next_boundary asserts the 2 edges it links already share one
    // boundary_index -- which spliceA_before/spliceA_after (and spliceB's
    // pair) generally do NOT yet, if this vertex's 2 bonds were on 2
    // originally-distinct loops. So relabel first, splice second.
    //
    // spliceA_after..spliceB_before is exactly the remnant of "passage 2"'s
    // original loop (bidxBefore2) that survives the deletion -- walkable
    // right now via its own still-intact nextid_boundary chain (nothing
    // deleted lies on this stretch; we stop deliberately at spliceB_before
    // rather than continuing onto its own nextid_boundary, which still
    // dangles toward a now-deleted edge). Likewise spliceB_after..spliceA_before
    // is passage 1's surviving remnant (bidxBefore1).
    if (wereSameLoop)
    {
        // The 2 passages were already the same loop (a doubleboundary
        // vertex visited twice within it) -- removing the bridge pinches
        // it into 2 separate loops. Passage 1's remnant keeps bidxBefore1;
        // give passage 2's remnant a fresh index.
        int freshBidx = fresh_boundary_index(g);
        int wi = g.heidtoindex[spliceA_after];
        for (int step = 0; step <= g.Nhe; step++)
        {
            g.he[wi].boundary_index = freshBidx;
            if (g.he[wi].id == spliceB_before)
            {
                break;
            }
            wi = g.heidtoindex[g.he[wi].nextid_boundary];
        }
        g.Nboundary++;
    }
    else
    {
        // 2 distinct loops are being joined into 1 -- relabel passage 2's
        // remnant (currently bidxBefore2) to match passage 1's (bidxBefore1).
        int wi = g.heidtoindex[spliceA_after];
        for (int step = 0; step <= g.Nhe; step++)
        {
            g.he[wi].boundary_index = bidxBefore1;
            if (g.he[wi].id == spliceB_before)
            {
                break;
            }
            wi = g.heidtoindex[g.he[wi].nextid_boundary];
        }
        g.Nboundary--;
    }

    g.set_prev_next_boundary(spliceA_before, spliceA_after);
    g.set_prev_next_boundary(spliceB_before, spliceB_after);
    g.update_boundary();

    for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
    {
        if (*it != vid0)
        {
            g.update_neigh_vertex(*it);
        }
    }

    std::cout << "bridge monomer removed!" << endl;
    return 1;
}

void MC::get_dimer_etypes(int etypeheid0, int etypenew1, int etypenew2)
{

    if (etypeheid0 == 0)
    {
        if (gsl_rng_uniform(rg) < .5)
        {
            etypenew1 = 1;
            etypenew2 = 2;
        } //ba
        else
        {
            etypenew1 = 0;
            etypenew2 = 0;
        }
    }

    else if (etypeheid0 == 3)
    {
        if (gsl_rng_uniform(rg) < .5)
        {
            etypenew1 = 3;
            etypenew2 = 3;
        } //ba
        else
        {
            etypenew1 = 1;
            etypenew2 = 2;
        }
    }

    else if (etypeheid0 == 1)
    {
        if (gsl_rng_uniform(rg) < .5)
        {
            etypenew1 = 2;
            etypenew2 = 0;
        } //ba
        else
        {
            etypenew1 = 2;
            etypenew2 = 3;
        }
    }

    else if (etypeheid0 == 2)
    {
        if (gsl_rng_uniform(rg) < .5)
        {
            etypenew1 = 0;
            etypenew2 = 1;
        }
        else
        {
            etypenew1 = 3;
            etypenew2 = 1;
        }
    }
    //std::cout << "adding dimer"<<endl;
    // Based on concentration
    /*    if (gsl_rng_uniform(r) < g.cdProb) {
                    if (gsl_rng_uniform(r) < 0.5) {etypenew1=0;}
                    else {etypenew1=3; }
                } 
                else{
                    if (gsl_rng_uniform(r) < 0.5) {etypenew1=1;}
                    else {etypenew1=2; } 

                } 

                if (gsl_rng_uniform(r) < g.cdProb) {
                    if (gsl_rng_uniform(r) < 0.5) {etypenew2=0;}
                    else {etypenew2=3; }
                } 
                else{
                    if (gsl_rng_uniform(r) < 0.5) {etypenew2=1;}
                    else {etypenew2=2; } 

                }*/
    //std::cout << "new types are etypenew1= " <<etypenew1 << " etypenew2 "  << etypenew2<<endl;
    //etypenew1=gsl_rng_uniform_int(r,4);
    //etypenew2=gsl_rng_uniform_int(r,4);
}

int MC::force_add_monomer_with_next(System &g, int heid0, int xid)
{

    //std::cout << "in force_add_monomer_with_next" <<endl;
    g.update_normals();

    if (g.is_boundary(heid0) < 0)
    {
        std::cout << " cannot add not on the !" << endl;
        std::exit(-1);
    }
    //double gbb=0;

    int heindex0 = g.heidtoindex[heid0];
    int etypeheid0 = g.he[heindex0].type;

    int bi = g.he[heindex0].boundary_index;
    //temp test
    if (bi == -1)
    {
        std::cout << "wrong boundary index in add monomer dimer" << endl;
        std::exit(-1);
    }

    //should not add if wedge fusion is possible
    g.update_fusion_pairs_he();

    if (g.he[heindex0].next_wedge_fusion_heid != -1 || g.he[heindex0].prev_wedge_fusion_heid != -1)
    {
        return -1;
    }
    //monomer with next

    //if (g.he[heindex0].nextid!=-1 && g.he[heindex0].previd!=-1) {std::cout <<" wrong not on boundary" <<endl; std::exit(-1); }
    //int xid = -1;

    int vid0 = g.is_bond_out_boundary(heid0);

    if (vid0 >= 0 && g.v[g.vidtoindex[g.he[heindex0].vin]].hein.size() < 6 && g.v[g.vidtoindex[g.he[g.heidtoindex[g.he[heindex0].nextid]].vin]].hein.size() < 6)
    {

        if (g.he[g.heidtoindex[g.he[heindex0].nextid]].next_wedge_fusion_heid != -1 || g.he[g.heidtoindex[g.he[heindex0].nextid]].prev_wedge_fusion_heid != -1)
        {
            //std::cout << "g.he[heindex0].next_wedge_fusion_heid "<<g.he[heindex0].next_wedge_fusion_heid<<endl;
            //std::cout << "g.he[g.heidtoindex[g.he[heindex0].previd]].next_wedge_fusion_heid " << g.he[g.heidtoindex[g.he[heindex0].previd]].next_wedge_fusion_heid<<endl;
            //std::cout << "g.he[g.heidtoindex[g.he[heindex0].nextid]].next_wedge_fusion_heid" <<g.he[g.heidtoindex[g.he[heindex0].nextid]].next_wedge_fusion_heid <<endl;
            //std::exit(-1);
            return -1;
        }

        //std::cout << "00 add monomer with next"<<endl;
        /* ToDo unify add with next and add with prev */
        //int thisprev_heid=heid0;
        //int thisnext_heid=g.he[heindex0].nextid;
        //xid = g.he[heindex0].nextid;
        int xidindex = g.heidtoindex[xid];

        if (g.is_bond_in_boundary(xid) != vid0 || g.is_bond_out_boundary(xid) != -1)
        {
            std::cout << "wrong bound on boundary" << endl;
            std::exit(-1);
        }
        else
        {
            //std::cout << "try add monomer" <<endl;
            int etypenew = -1;

            int etypexid = g.he[g.heidtoindex[xid]].type;
            // SELECTED TYPES

            /*if ((etypeheid0 == 2) && ((etypexid == 0) || (etypexid == 3)))
            {
                etypenew = 1;
            }
            else if (((etypeheid0 == 3) || (etypeheid0 == 0)) && (etypexid == 1))
            {
                etypenew = 2;
            }
            else if (((etypeheid0 == 3) && (etypexid == 3)))
            {
                etypenew = 3;
            }
            else if (((etypeheid0 == 0) && (etypexid == 0)) || ((etypeheid0 == 1) && (etypexid == 2)))
            {
                etypenew = 0;
            }
            else if ((etypeheid0 == 1) && (etypexid == 2))
            {
                if (gsl_rng_uniform(r) < 0.5)
                {
                    etypenew = 0;
                }
                else
                {
                    etypenew = 3;
                }
            }
            else
            {
                etypenew = gsl_rng_uniform_int(r, 4);
            }*/
		etypenew=gsl_rng_uniform_int(rg, 4);
            // TYPES BASED ON Concentration
            /*if (gsl_rng_uniform(r) < g.cdProb) {
                    if (gsl_rng_uniform(r) < 0.5) {etypenew=0;}
                    else {etypenew=3; }
                } 
                else{
                    if (gsl_rng_uniform(r) < 0.5) {etypenew=1;}
                    else {etypenew=2; } 

                }  */
            // etypenew=gsl_rng_uniform_int(r,4);

            bool drug0 = 0;
            //bool drug1=0;
            /*if ((etypenew==3) ||(etypenew==0) ) {
                if (gsl_rng_uniform(r) < g.drugProb) {drug0=1; }
                if (gsl_rng_uniform(r) < g.drugProb) {drug1=1;  }
                }*/
            //std::cout << "g.he[heindex0].din" << g.he[heindex0].din<<endl;
            double gbb = g.find_dg(etypenew, etypeheid0, g.he[heindex0].din);
            gbb += g.find_dg(etypexid, etypenew, drug0);
            //std::cout << "add_monomer with prev" <<endl;

            //double e1=g.bend_energy(heindex0) + g.bend_energy(xidindex);
            int x = g.add_monomer(heid0, xid, etypenew);
            //int Nhelast2index = g.heidtoindex[g.Nhelast - 2];
            if (x > 0)
            {
                //double de=g.monomer_energy(g.Nhelast-1);
                int voutid = g.he[heindex0].vout;
                int vinid = g.he[xidindex].vin;
                vector<int> vecupdate;
                vecupdate.push_back(vinid);
                vecupdate.push_back(voutid);
                g.update_half_edge(heid0);
                g.update_half_edge(g.he[heindex0].opid);
                g.update_half_edge(xid);
                g.update_half_edge(g.he[xidindex].opid);
                g.update_half_edge(g.Nhelast - 1);
                //g.he[g.heidtoindex(g.Nhelast-1)].din=drug1;
                g.update_half_edge(g.Nhelast - 2);
                //g.he[g.heidtoindex[g.Nhelast-2]].din=drug0;
                g.he[g.heidtoindex[g.Nhelast - 1]].boundary_index = bi; // update boundary index
                g.update_boundary();
                double de = g.stretch_energy(g.heidtoindex[g.Nhelast - 2]);

                de += g.dimer_bend_energy(g.heidtoindex[g.Nhelast - 2]) + g.dimer_bend_energy(xidindex);
                de += g.bend_energy(heindex0) + g.bend_energy(xidindex); //-e1; // g.dimer_bend_energy(heindex0);
                //de+=  ; //g.monomer_energy(heid0);
                //std::cout << " de is " << de <<endl;
                //double e2=g.compute_energy();
                //de += g.gb * 3 - g.mu;
                //gbb=gb0next+gb0prev;
                de += gbb - g.mu[etypenew];
                /*int vinid=g.he[g.heidtoindex[g.Nhelast - 1]].vin;
                    int vindex0=g.vidtoindex[vinid];
                    g.update_neigh_vertex(vinid);
                    if (g.v[vindex0].vneigh.size() > 0)
                    {
                        for (vector<int>::iterator it =g. v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
                        {	
                            g.update_neigh_vertex(*it);
                        }
                    }
                    int voutid=g.he[g.heidtoindex[g.Nhelast - 1]].vout;
                    vindex0=g.vidtoindex[voutid];
                    if (g.v[vindex0].vneigh.size() > 0)
                    {
                        for (vector<int>::iterator it =g. v[vindex0].vneigh.begin(); it != g.v[vindex0].vneigh.end(); ++it)
                        {	
                            g.update_neigh_vertex(*it);
                        }
                    }*/

                //double crit = 2.*g.z*g.K*g.K*g.K*exp((-de)/g.T);

                double crit = 1; //exp((-de) / g.T) / 2;
                int overlapflag = -1;

                /* check overlap */
                for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                {
                    if (g.check_overlap_g(*it) < 0)
                        overlapflag = 1;
                }

                if (gsl_rng_uniform(rg) < crit && overlapflag == -1)
                {
                    //ToDo
                    // update next_prevoius surface

                    g.he[g.heidtoindex[g.Nhelast - 1]].boundary_index = bi;
                    g.v[g.vidtoindex[vid0]].doubleboundary = -1;
                    //if triangle otherside close it
                    if (g.he[g.heidtoindex[g.he[xidindex].nextid_boundary]].vout == g.he[g.heidtoindex[g.he[heindex0].previd_boundary]].vin)
                    {
                        g.set_prev_next(g.he[heindex0].previd_boundary, g.he[xidindex].nextid_boundary, g.Nhelast - 1);
                        g.set_prev_next(g.he[xidindex].nextid_boundary, g.Nhelast - 1, g.he[heindex0].previd_boundary);
                        g.set_prev_next(g.Nhelast - 1, g.he[heindex0].previd_boundary, g.he[xidindex].nextid_boundary);
                        g.Nboundary--;
                    }

                    //std::cout << "00 added monomer with next accepted"<<endl;
                    vecupdate.clear();
                    return 1;
                }
                /*deleting the added monomer */
                else
                {
                    /* ToDo update this with delete monomer */

                    int nextid0 = g.he[g.heidtoindex[g.Nhelast - 2]].nextid;
                    int previd0 = g.he[g.heidtoindex[g.Nhelast - 2]].previd;
                    int nextidboundary0 = g.he[g.heidtoindex[g.Nhelast - 1]].nextid_boundary;
                    int previdboundary0 = g.he[g.heidtoindex[g.Nhelast - 1]].previd_boundary;
                    //int xidindex=g.heidtoindex[xid];
                    if (nextid0 == -1 || previd0 == -1)
                    {
                        std::cout << "not accepted in add monomer!" << endl;
                        std::exit(-1);
                    }
                    if (g.delete_edge(g.Nhelast - 1) > 0)
                    {

                        g.he[heindex0].previd = -1;
                        g.he[xidindex].nextid = -1;

                        g.update_half_edge(heid0);
                        g.update_half_edge(g.he[heindex0].opid);
                        g.update_half_edge(xid);
                        g.update_half_edge(g.he[xidindex].opid);

                        // update boundary_index
                        g.he[heindex0].boundary_index = bi;
                        g.he[xidindex].boundary_index = bi;
                        g.set_prev_next_boundary(xid, nextidboundary0);
                        g.set_prev_next_boundary(previdboundary0, heid0);
                        g.set_prev_next_boundary(heid0, xid);
//                        std::cout << "updating index (l 5821)" << std::endl;
                        g.update_index();
                        //std::cout << " MONOMER REMOVED AFTER addition xid1" <<endl;

                        for (vector<int>::iterator it = vecupdate.begin(); it != vecupdate.end(); ++it)
                        {
                            g.update_neigh_vertex(*it);
                        }

                        // no need to update nex previous surface
                        //std::cout << "00 added monomer with next removed"<<endl;
                        vecupdate.clear();
                        return -1;
                    }
                    else
                    {
                        std::cout << " could not delete_monomer HERE 4444";
                        std::exit(-1);
                    }
                }
            }
            else
            {

                //std::cout << "could not add monomer" <<endl;
                return -1;
            }
        }
    }
    return 0;
}

int MC::check_vout_in_vid(System &g){
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        //std::cout << "it->vout: " << it->vout << std::endl;
        int vout_in_v = 0;
        for (vector<VTX>::iterator it2 = g.v.begin(); it2 != g.v.end(); ++it2){
            //std::cout << "it2->vid: " << it2->vid << std::endl;
            if(it->vout==it2->vid) vout_in_v = 1;
        }
        if (vout_in_v==0){
            std::cout << "WARNING: in check_vout_in_vid, vout (" << it->vout << ") is not in the vextex id list!" << std::endl;
            //exit(-1);
        }
    }
}

int MC::check_vid_in_vout(System &g, int vid){
    int vid_in_vout = 0;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
    {
        if(it->vout == vid) vid_in_vout++;
    }
    if (vid_in_vout>0){
        return vid_in_vout;
    }
    else{
        return 0;
    }
}
