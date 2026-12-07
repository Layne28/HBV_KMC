#include "System.hpp"
#include <algorithm>
#include <cctype>
//using namespace std;

System::System(ParamDict &theParams, gsl_rng *&the_rg) {

    //Set RNG
    rg = the_rg;

    /*** First assign default values to parameters ***/
    obs = nullptr;
	Test_assembly = 0;
	Nvlast = 0;
	Nhelast = 0;
	Ntype = 0;
	Nv = 0;
	Nv5 = 0;
	Nv6 = 0;
	Nhe = 0;
	Nd = 0; //no. of CAMs
	epsilon = nullptr;
	kappa = nullptr;
	kappaPhi = nullptr;
	l0 = nullptr;
	l0h = nullptr;
	theta0 = nullptr;
	phi0 = nullptr;
	dmu = 0;
	dG_apoholo = 0;
	ks0 = 0;
	kd0 = 0;
	dg01 = 0;
	dg20 = 0;
	dg33 = 0;
	dg00 = 0;
	dgother = 0;
	dgintraAB = 0;
	dgintraCD = 0;

	//Initialize other defaults
	initialize(4); //4 is the default number of types

	//Set equilibrium bond lengths
    l0[0] = 1.05;
    l0[1] = .95;
    l0[2] = .95;
    l0[3] = 1.05;

    //Set default equilibrium bond lengths in the holo state (same as apo by default, i.e. no effect unless overridden)
    l0h[0] = 1.05;
    l0h[1] = .95;
    l0h[2] = .95;
    l0h[3] = 1.05;

    //Set default equilibrium bond angles (note: in the paper, this is theta0!)
    phi0[0] = 1.05; //DC-CD
    phi0[1] = 1.17; //BA-AB
    phi0[2] = .98;  //AB-CD
    phi0[3] = 1.05; //AB-DC

    xi = .5;
    T = 1; //temperature
    Nd = 0;

    //Then assign from ParamDict if there
    do_paramdict_assign(theParams);


	/*** Assign "computed" parameters ***/
	epsilon[1] = epsilon[0];
	epsilon[2] = epsilon[0];
	epsilon[3] = epsilon[0];
	kappa[1] = kappa[0];
	kappa[2] = kappa[0];
	kappa[3] = kappa[0];
	kappaPhi[1] = kappaPhi[0];
	kappaPhi[2] = kappaPhi[0];
	kappaPhi[3] = kappaPhi[0];
	theta0[2] = theta0[1];//theta0[0];
	theta0[3] = 0.0;//theta0[0];
	mu[3] = mu[0];
	mu[1] = mu[0] + dmu;
	mu[2] = mu[1];

	std::cout << mu[0] << " " << mu[1] << " " << mu[2] << " " << mu[3] << std::endl;

	/* GB (dimer-dimer interaction) parameters */
    for (int i = 0; i < Ntype; i++)
    {
        for (int j = 0; j < Ntype; j++)
        {

            if (i == 1 && j == 2) // BA-AB
                gb[i][j] = (1 + dg12) * gb0;
            else if (i == 0 && j == 1) // CD-AB (T3)
                gb[i][j] = (1 + dg01) * gb0;
            else if (i == 3 && j == 1) // DC-AB
                gb[i][j] = (1 + dg01) * gb0;
            else if (i == 2 && j == 0) // AB-DC
                gb[i][j] = (1 + dg20) * gb0;
            else if (i == 2 && j == 3) // AB-DC
                gb[i][j] = (1 + dg20) * gb0;
            else if (i == 3 && j == 3) // DC-DC
                gb[i][j] = (1 + dg33) * gb0;
            else if (i == 0 && j == 0) // CD-CD
                gb[i][j] = (1 + dg00) * gb0;
            else if (i == 0 && j == 3) // CD-DC
                gb[i][j] = (1 + dgother) * gb0;
            else if (i == 3 && j == 0) // DC-CD
                gb[i][j] = (1 + dgother) * gb0;
            else
                gb[i][j] = (1 + dgother) * gb0;
        }
    }

 	// for (int i = 0; i < Ntype; i++)
    // {
    //     for (int j = 0; j < Ntype; j++)
    //     {
    //         if( i == 0 && j == 0)
    //             gdrug[i][j] = gdrug0;
    //         else
    //             gdrug[i][j] = 0;
    //     }
    // }


    // for (int i = 0; i < Ntype; i++)
    // {
    //     for (int j = 0; j < Ntype; j++)
    //     {
	//  if(i==0){
    //         if( j == 0)
    //             gdrug[i][j] = 1.0*gdrug0;}
	// if(i==3){
	// 	if(j==3)
	// 		gdrug[i][j]= 1.0*gdrug0;}
    //     }
    // }

	// for (int i = 0; i < Ntype; i++)
    // {
    //     for (int j = 0; j < Ntype; j++)
    //     {
    //         if( i == 3 && j == 0)
    //             gdrug[i][j] = gdrug0;
	// 		if( i == 0 && j == 3)
    //             gdrug[i][j] = 2*gdrug0;
    //         else
    //             gdrug[i][j] = 0;
    //     }
    // }


    // for (int i = 0; i < Ntype; i++)
    // {
    //     for (int j = 0; j < Ntype; j++)
    //     {
	// 	if(i==0){
	// 			if( j == 0 || j==3) 
	// 				gdrug[i][j] = gdrug0;}
	// 	if(i==3){
	// 		if(j==0 || j==3) 
	// 			gdrug[i][j]= gdrug0;}
    //     }
    // }
	for (int i = 0; i < Ntype; i++)
    {
        for (int j = 0; j < Ntype; j++)
        {
			if(i==0 && j==0){ //CD-CD
				//gdrug[i][j] = gdrug0-5.88; //LBF added 072125
				//std::cout << -gb[0][0]+gb[3][3] << std::endl;
				gdrug[i][j] = gdrug0-gb[0][0]+gb[3][3]; //makes DC like CD when drug binds
			}
			if(i==3 && j==3){ //DC-DC
				gdrug[i][j] = gdrug0;
			}
        }
    }

	// gaussian
    double alp=1;
    
    l_thermal_kappa = sqrt((3.0*l0[0]*l0[0]*alp*T/(2.0*kappa[0])));
    theta_thermal_kappa = sqrt(2.0*(alp*T/(kappa[0])));
    l_thermal_sigma = sqrt(2.0*(alp*T/epsilon[0]));
    //g.l_thermal_sigma = g.l_thermal_kappa;//sqrt(2.0*(alp*g.T/g.epsilon[0]));
    gaussian_sigma = 0.5 * l_thermal_kappa; 

	cout << "kappa0: " << kappa[0] << endl;
    cout << "l_thermal_sigma is " << l_thermal_sigma<<endl;
    cout << "l_thermal_kappa is " << l_thermal_kappa<<endl;
    cout << "theta_thermal_kappa is " << theta_thermal_kappa<<endl;
    cout << "gaussian sigma " << gaussian_sigma <<endl;

    //Initialize Particles
    //do_particle_init();

}

System::~System() {
// TODO Auto-generated destructor stub
	//delete[] v;
	//delete[] he;
	delete[] epsilon;
	delete[] kappa;
	delete[] kappaPhi;
	delete[] theta0;
	delete[] phi0;
	delete[] l0;
	delete[] l0h;
	delete[] mu;
	delete[] vidtoindex;
	delete[] heidtoindex;
	delete[] gb;
	delete[] gdrug;
	if (v.size() > 0)
	{
		v.clear();
	}
	if (he.size() > 0)
	{
		he.clear();
	}
	if (boundary.size() > 0)
	{
		boundary.clear();
	}
	if (boundaryv.size() > 0)
	{
		boundaryv.clear();
	}

	if (fusionv.size() > 0)
	{
		boundaryv.clear();
	}
}

void System::do_paramdict_assign(ParamDict &theParams) {

	//Random seed
	if(theParams.is_key("seed")) seed = std::stoi(theParams.get_value("seed"));
	//Bond spring constants
	if(theParams.is_key("epsilon0")) epsilon[0] = std::stod(theParams.get_value("epsilon0"));
	//Dihedral spring constant
	if(theParams.is_key("kappa0")) kappa[0] = std::stod(theParams.get_value("kappa0"));
	//Angle spring constant
	if(theParams.is_key("kappaPhi0")) kappaPhi[0] = std::stod(theParams.get_value("kappaPhi0"));
	//Bond angles
	if(theParams.is_key("phi0")) phi0[0] = std::stod(theParams.get_value("phi0"));
	if(theParams.is_key("phi1")) phi0[1] = std::stod(theParams.get_value("phi1"));
	if(theParams.is_key("phi2")) phi0[2] = std::stod(theParams.get_value("phi2"));
	if(theParams.is_key("phi3")) phi0[3] = std::stod(theParams.get_value("phi3"));
	//Dihedral angles
	if(theParams.is_key("theta0")) theta0[0] = std::stod(theParams.get_value("theta0"));
	if(theParams.is_key("theta1")) theta0[1] = std::stod(theParams.get_value("theta1"));
	//Overall binding free energy (aka "LnK")
	if(theParams.is_key("gb0")) gb0 = std::stod(theParams.get_value("gb0"));
	if(theParams.is_key("dg")) dg = std::stod(theParams.get_value("dg"));
	if(theParams.is_key("dgintraAB")) dgintraAB = std::stod(theParams.get_value("dgintraAB"));
	if(theParams.is_key("dgintraCD")) dgintraCD = std::stod(theParams.get_value("dgintraCD"));
	//Chemical potentials
	if(theParams.is_key("muCD")) mu[0] = std::stod(theParams.get_value("muCD"));
	if(theParams.is_key("dmu")) dmu = std::stod(theParams.get_value("dmu"));
	//Equilibrium bond lengths, apo state (index 0/3 = CD/DC family, 1/2 = BA/AB family)
	if(theParams.is_key("l0_CD")) { l0[0] = std::stod(theParams.get_value("l0_CD")); l0[3] = l0[0]; }
	if(theParams.is_key("l0_AB")) { l0[1] = std::stod(theParams.get_value("l0_AB")); l0[2] = l0[1]; }
	//Equilibrium bond lengths, holo state (defaults to the apo value set above unless overridden)
	if(theParams.is_key("l0_CD_holo")) { l0h[0] = std::stod(theParams.get_value("l0_CD_holo")); l0h[3] = l0h[0]; }
	if(theParams.is_key("l0_AB_holo")) { l0h[1] = std::stod(theParams.get_value("l0_AB_holo")); l0h[2] = l0h[1]; }
	//Per-type equilibrium bond lengths (l0..l3 apo, l0h..l3h holo); override the family keys above
	//Holo lengths not given explicitly fall back to the apo value
	for (int i = 0; i < Ntype; i++)
	{
		std::string key = "l" + std::to_string(i);
		if(theParams.is_key(key)) l0[i] = std::stod(theParams.get_value(key));
	}
	for (int i = 0; i < Ntype; i++)
	{
		std::string key = "l" + std::to_string(i) + "h";
		if(theParams.is_key(key)) l0h[i] = std::stod(theParams.get_value(key));
		else if(!theParams.is_key(i == 0 || i == 3 ? "l0_CD_holo" : "l0_AB_holo")) l0h[i] = l0[i];
	}
	//Conformational (apo/holo) free energy difference, G_holo - G_apo
	if(theParams.is_key("dG_apoholo")) dG_apoholo = std::stod(theParams.get_value("dG_apoholo"));
	//if(theParams.is_key("muAB")) mu[1] = std::stod(theParams.get_value("muAB"));
	//Drug chemical potential
	if(theParams.is_key("mudrug")) mudrug = std::stod(theParams.get_value("mudrug"));
	//Drug binding free energy
	if(theParams.is_key("gdrug0")) gdrug0 = std::stod(theParams.get_value("gdrug0"));
	//Drug binding rate
	if(theParams.is_key("kd0")) kd0 = std::stod(theParams.get_value("kd0"));
	//Relative rate of dimer binding to elastic relaxation
	if(theParams.is_key("ks0")) ks0 = std::stod(theParams.get_value("ks0"));
	//Dimer-dimer interaction parameters
	if(theParams.is_key("dg12")) dg12 = std::stod(theParams.get_value("dg12"));
	if(theParams.is_key("dg01")) dg01 = std::stod(theParams.get_value("dg01"));
	if(theParams.is_key("dg20")) dg20 = std::stod(theParams.get_value("dg20"));
	if(theParams.is_key("dg33")) dg33 = std::stod(theParams.get_value("dg33"));
	if(theParams.is_key("dg00")) dg00 = std::stod(theParams.get_value("dg00"));
	if(theParams.is_key("dgother")) dgother = std::stod(theParams.get_value("dgother"));

	if(theParams.is_key("lenpoints")) lenpoints = std::stol(theParams.get_value("lenpoints"));
	std::cout << "lenpoints:" << lenpoints << std::endl;

	if(theParams.is_key("debug_vindex")) debug_vindex = std::stoi(theParams.get_value("debug_vindex"));
}


//void System::do_particle_init() {
//}


// void System::zero_com() {

//     arma::vec com(dim, arma::fill::zeros);
//     for (int i=0; i<N; i++) {
//         com += particles[i].pos;
//     }
//     for (int i=0; i<N; i++) {
//         particles[i].pos -= com/N;
//     }
// }

// arma::vec System::get_com() {

//     arma::vec com(dim, arma::fill::zeros);
//     for (int i=0; i<N; i++) {
//         com += particles[i].pos;
//     }
//     return com;
// }

void System::initialize(int Ntype0)
{
	Test_assembly=0; // for trial runs =1
	Nvlast=0;
	Nhelast=0;
	Ntype=Ntype0;
	Nv=0;
	Nv5=0;
	Nv6=0;
	Nhe=0;
	Nsurf=0;
	Nd=0;
	NAB=0;
	NAB_in=0;
	NCD=0;
	NCD_T4=0;
	NCD_T3=0;
	NCD_T4_in=0;
	NCD_T3_in=0;
	NCD_Hex=0;
	NCD_other=0;
	Nv_in=0;
	Nhe_in=0;
	Nboundary=1;
	Nboundarylast=0;
	accepted_vmove=0;
	rejected_vmove=0;

	all_neigh=0;
	gb0=0;
	dg=0;
	mudimer=0;
	mudrug=0;

	gaussian_sigma=0;
	l_thermal_sigma=0;
	l_thermal_kappa=0;
	theta_thermal_kappa=0;

	drugProb=0;
	T=1;

	xi=0;

	//lenpoints = 20000000;
	dist_points = new double *[lenpoints];

	for (int i = 0; i < lenpoints; i++)
	{
		dist_points[i] = new double[3];
		for (int j = 0; j < 3; j++)
		{
			dist_points[i][j]=0.0;
		}
	}

	int vhe_points = 100*lenpoints;//2000000000;
	vidtoindex = new int[vhe_points];//[lenpoints];
	heidtoindex = new int[vhe_points];//[lenpoints];
	epsilon = new double[Ntype];
	kappa = new double[Ntype];
	kappaPhi = new double[Ntype];
	theta0 = new double[Ntype];
	l0 = new double[Ntype];
	l0h = new double[Ntype];
	phi0 = new double[Ntype];
	mu = new double[Ntype];
	gb = new double *[Ntype];
	gdrug = new double *[Ntype];

	for (int i = 0; i < Ntype; i++)
	{
		epsilon[i] = -1;
		kappa[i] = -1;
		kappaPhi[i] = -1;
		phi0[i] = -1;
		theta0[i] = -1;
		l0[i] = -1;
		l0h[i] = -1;
		gb[i] = new double[Ntype];
		gdrug[i] = new double[Ntype];
		for (int j = 0; j < Ntype; j++)
		{
			gb[i][j] = 0;
			gdrug[i][j] = 0;
		}
	}

	//for (int i = 0; i < lenpoints; i++)
	//for (int i = 0; i < 10000000; i++) //241125 is this the culprit?
	for (int i = 0; i < vhe_points; i++)
	{
		vidtoindex[i] = -1;
		heidtoindex[i] = -1;
	}
}

void System::update_index()
{
	////////////////////////////////
	//Clear vertex and half-edge IDs
	////////////////////////////////

	for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
	{
		//it->hesurfinid=-1;
		if (it->hein.size() > 0)
		{
			it->hein.clear();
		}
		vidtoindex[it->vid] = -1;
	}
	//cout <<"T1" <<endl;

	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		heidtoindex[it->id] = -1;
	}

	////////////////////////////////
	//Set new vertex and half-edge IDs
	////////////////////////////////

	//cout <<"T2" <<endl;
	for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
	{

		vidtoindex[it->vid] = distance(v.begin(), it);
		// if (debug_vindex==1){
		// 	cout << "vid :" << it->vid << " vindex" <<  distance(v.begin(),it) <<endl;	
		// }
		//cout << "vid :" << it->vid << "vindex" <<  distance(v.begin(),it) <<endl;
	}
	//cout <<"T3" <<endl;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		heidtoindex[it->id] = distance(he.begin(), it);
		// if (debug_vindex==1){
		// 	cout << "heid: " << it->id << " heindex" <<  distance(he.begin(),it) <<endl;
		// }
	}
	//cout <<"T4" <<endl;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		// std::cout << "TEST..." << std::endl;
		// std::cout << "it->id: " << it->id << std::endl;
		// std::cout << "it->vout: " << it->vout << std::endl;
		// std::cout << "vidtoindex[it->vout]: " << vidtoindex[it->vout] << std::endl;
		int vout_in_v = 0;
		for (vector<VTX>::iterator it2 = v.begin(); it2 != v.end(); ++it2){
			if(it->vout==it2->vid) vout_in_v = 1;
		}
		if (vout_in_v==0){
			std::cout << "WARNING: in update_index, vout (" << it->vout << ") is not in the vextex id list!" << std::endl;
		}
		/*
		if (vout_in_v==0){
			std::cout << "Error: vout (" << it->vout << ") is not in the vextex id list!" << std::endl;
			exit(-1);
		}
		if (vidtoindex[it->vout]==-1){
			std::cout << "Error: in update_index()! vidtoindex[vout] is -1!" << std::endl;
			exit(-1);
		}
		*/
		v[vidtoindex[it->vout]].hein.push_back(it->id); //This line is giving a segfault
		//if ((is_boundary(it->id))>0 && (is_vboundary(it->vout)>0)) { v[vidtoindex[it->vout]].hesurfinid=it->id; }

		//v[vidtoindex[it->vin]].hein.push_back(*it);
	}
	//cout <<"T5" <<endl;
}

void System::compute_stretch_energy_apo_holo(double &eapo, double &eholo)
{
	//Bond stretching (strain) energy, each edge counted once, split by conformational state
	eapo = 0;
	eholo = 0;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		double e = stretch_energy(heidtoindex[it->id]) * .5;
		if (it->holo)
			eholo += e;
		else
			eapo += e;
	}
}

int System::count_holo_he()
{
	int nholo = 0;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		if (it->holo)
			nholo++;
	}
	return nholo;
}

void System::check_odd_neigh()
{
	int alln = 0;
	for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
	{
		alln += it->vneigh.size();
		//cout<< "vindex is " << distance(v.begin(),it) <<  " vid is" << it->vid ;
		//for (vector<int>::iterator itv = it->vneigh.begin(); itv != it->vneigh.end(); itv++)
		//{

		//	cout <<"     neighbors are " << *itv << " vindex is " << vidtoindex[*itv];
		//	if (vidtoindex[*itv]==-1) { cout << "wrong neighbor" <<endl; exit(-1);}
		//}
		//cout <<endl;
	}
	if (alln % 2 != 0)
	{
		update_neigh();
		alln = 0;
		for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
		{
			alln += it->vneigh.size();
			//cout<< "vindex is " << distance(v.begin(),it) <<  " vid is" << it->vid ;
			//for (vector<int>::iterator itv = it->vneigh.begin(); itv != it->vneigh.end(); itv++)
			//{

			//	cout <<"     neighbors are " << *itv << " vindex is " << vidtoindex[*itv];
			//	if (vidtoindex[*itv]==-1) { cout << "wrong neighbor" <<endl; exit(-1);}
			//}
			//cout <<endl;
		}
		if (alln % 2 != 0)
		{
			cout << " check_neigh odd neighbors" << endl;
			exit(-1);
		}
	}
}

void System::update_neigh_vertex(int vid0)
{
	int vindex0 = vidtoindex[vid0];
	if (v[vindex0].vneigh.size() > 0)
	{
		v[vindex0].vneigh.clear();
	}
	for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
	{
		if (vid0 != it->vid && connected(vid0, it->vid) < 0)
		{ //} && next_connected(vid0,it->vid)<0){
			if (veclen(v[vindex0].co, it->co) < 3* xi)
			{
				v[vindex0].vneigh.push_back(it->vid);
			}
		}
	}
}

void System::update_neigh_vertex_and_neigh(int vid0)
{
	/* update current neighbors */
	for (vector<int>::iterator vit = v[vidtoindex[vid0]].vneigh.begin(); vit != v[vidtoindex[vid0]].vneigh.end(); ++vit)
	{
		update_neigh_vertex(*vit);
	}

	/* update this vertex */
	update_neigh_vertex(vid0);

	/* update new neighbors */
	for (vector<int>::iterator vit = v[vidtoindex[vid0]].vneigh.begin(); vit != v[vidtoindex[vid0]].vneigh.end(); ++vit)
	{
		update_neigh_vertex(*vit);
	}
}

void System::update_neigh()
{
	//cout << "update_neigh()"<<endl;
	for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
	{
		if (it->vneigh.size() > 0)
		{
			it->vneigh.clear();
		}
	}

	for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
	{
		update_neigh_vertex(it->vid);
		/*for (vector<VTX>::iterator secondit = v.begin(); secondit != v.end(); ++secondit)
		{
			if (it->vid != secondit->vid && connected(it->vid, secondit->vid) < 0)
			{ //&& next_connected(it->vid,secondit->vid)<0){
				if (veclen(it->co, secondit->co) < 2 * xi)
				{
					it->vneigh.push_back(secondit->vid);
				}
			}
		}*/
	}
}

/****************** update boundary **********************/
/* This function updates the boundary related parameters */
/* Since I am keeping track of everything, (ToDo) it is possible to just keep it as validation step */

void System::update_boundary()
{
	//This function does not seem to work for the initial diamond configuration
	Nsurf = 0;
	NAB = 0;
	NCD = 0;

	//cout << "in update boundary"<<endl;

	//clear the boundary
	if (boundary.size() > 0)
		boundary.clear();
	if (boundaryv.size() > 0)
		boundaryv.clear();
	if (boundaryvbond.size() > 0)
		boundaryvbond.clear();

	//clear hein, hebundaryoutid hebundaryoutid2 (for double boundary) , update all_neigh
	all_neigh = 0;
	for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
	{
		it->heboundaryoutid = -1;
		it->heboundaryoutid2 = -1;
		if (it->hein.size() > 0)
			it->hein.clear();
		all_neigh += it->vneigh.size();
	}

	//UPDATE INDICES
	update_index(); // this also update hein for vertices // why not here?

	// Update boundaryheid , boundaryv (he->vin) , boundaryvbond
	// if !double surf ->

	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		////cout << " heid" << it->id <<" boundary_index " << it->boundary_index <<endl;
		//it->nextid_boundary=-1;
		//it->previd_boundary=-1;

		if (it->type == 0)
			NCD++;
		if (it->type == 1)
			NAB++;

		// update vertex hein and double check boundary_index

		if (is_boundary(it->id) > 0)
		{
			boundary.push_back(it->id);

			//all vertices have heboundaryoutid , doubleboundaries have 2
			v[vidtoindex[it->vin]].heboundaryoutid = it->id;

			boundaryv.push_back(it->vin);
			//cout << "boundary updated with edge id " << it->id << endl<< endl;
			//if (it->boundary_index==-1) { it->boundary_index=0;}
			//cout << " in update boundary - wrong boundary boundary index"<<endl; cout << " heid" << it->id <<" boundary_index " << it->boundary_index <<endl; exit(-1);}
		}

		//else {
		//if (it->boundary_index!=-1) { it->boundary_index=-1;}
		//cout << " in update boundary - wrong inside boundary_index"<<endl; cout << " heid" << it->id <<" boundary_index " << it->boundary_index <<endl;exit(-1);}
		//}

		if (is_bond_in_boundary(it->id) >= 0)
		{
			boundaryvbond.push_back(it->vin);
		}

		if (it->vin == -1 || it->vout == -1)
		{
			cout << " update_boundary ! error in vin vout of edge " << it->id << " it->vin " << it->vin << " it->vout " << it->vout << endl;
			exit(-1);
		}

		if (vidtoindex[it->vin] == -1 || vidtoindex[it->vout] == -1)
		{
			cout << " update_boundary ! error in vin vout of edge " << it->id << " vidtoindex[it->vin] " << vidtoindex[it->vin] << " vidtoindex[it->vout] " << vidtoindex[it->vout] << endl;
			exit(-1);
		}
	}
	//cout << "in update boundary 222"<<endl;
	int N_doubleboundary = 0;
	// update doubleboundary vertices
	for (vector<int>::iterator vt = boundaryv.begin(); vt != boundaryv.end(); ++vt)
	{
		int vindex0 = vidtoindex[*vt];

		v[vindex0].doubleboundary = -1;

		int nboundary = 0;

		for (vector<int>::iterator it = v[vindex0].hein.begin(); it != v[vindex0].hein.end(); ++it)
		{
			if (is_boundary(*it) > 0)
				nboundary++;
		}

		if (nboundary == 2)
		{
			//cout << "*vt " << *vt << "doubleboundary" << v[vindex0].doubleboundary << endl;
			v[vindex0].doubleboundary = 1;
			N_doubleboundary++;
		}
	}
	//g.Nboundary=N_doubleboundary+1;
	// now go over the boundary again and add the heboundaryoutid2
	for (vector<int>::iterator it = boundary.begin(); it != boundary.end(); ++it)
	{

		int vin0 = he[heidtoindex[*it]].vin;
		if (v[vidtoindex[vin0]].doubleboundary == 1)
		{
			if ((v[vidtoindex[vin0]].heboundaryoutid != *it) && (v[vidtoindex[vin0]].heboundaryoutid2 == -1))
			{
				v[vidtoindex[vin0]].heboundaryoutid2 = *it;
			}
		}
	}
	//cout << "in update boundary 333"<<endl;
	//if (Nboundary != 1) cout << "AFTER first set of initialization in update boundary"<<endl;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		update_half_edge(it->id);

		/*LBF 072225: This really shouldn't be hard-coded, but I added 
		  Nhe==8 to detect diamonds*/
		if (Nhe == 6 || Nhe==10)  //(Nboundary == 1)
		{
			//std::cout << "TEST" << std::endl;
			if (is_boundary(it->id) > 0)
			{
				if (it->boundary_index == -1)
				{
					it->boundary_index = 0;
				}
				//cout << " in update boundary - wrong boundary boundary index"<<endl; cout << " heid" << it->id <<" boundary_index " << it->boundary_index <<endl; exit(-1);}
				//update boundary_nextindex, but only where the link is missing or
				//invalid (e.g. a freshly built seed): rebuilding it from
				//heboundaryoutid assumes a single simple loop and scrambles a
				//pinched remnant whose links the moves have already set
				int nb = it->nextid_boundary;
				bool valid = (nb != -1 && heidtoindex[nb] >= 0 && he[heidtoindex[nb]].vin == it->vout &&
							  is_boundary(nb) > 0 && (it->nextid == -1 || it->nextid == nb));
				if (!valid)
				{
					it->nextid_boundary = v[vidtoindex[it->vout]].heboundaryoutid;
					he[heidtoindex[v[vidtoindex[it->vout]].heboundaryoutid]].previd_boundary = it->id;
				}
			}
			else
			{
				if (it->boundary_index != -1)
				{
					it->boundary_index = -1;
				}
				//cout << " in update boundary - wrong inside boundary_index"<<endl; cout << " heid" << it->id <<" boundary_index " << it->boundary_index <<endl;exit(-1);}
			}
		}
		else
		{

			if (is_boundary(it->id) > 0)
			{
				if (it->boundary_index == -1)
				{
					cout << " in update boundary - wrong boundary boundary index" << endl;
					cout << " heid " << it->id << " boundary_index " << it->boundary_index << endl;
					exit(-1);
				}

				/*************** Temp Test the nextid_boundary ******/
				if (it->boundary_index != he[heidtoindex[it->nextid_boundary]].boundary_index || it->boundary_index != he[heidtoindex[it->previd_boundary]].boundary_index)
				{
					cout << "error in boundary index" << endl;
					cout << " heid " << it->id << " boundary_index " << it->boundary_index;
					cout << " nextid_boundary " << it->nextid_boundary << " boundary index of nextid_boundary " << he[heidtoindex[it->nextid_boundary]].boundary_index;
					cout << " previd_boundary " << it->previd_boundary << " boundary index of previd_boundary " << he[heidtoindex[it->previd_boundary]].boundary_index << endl;
					exit(-1);
				}

				/*************** Temp Test the nextid_boundary ******/
				if (it->nextid != -1)
				{
					if (it->nextid_boundary != it->nextid)
					{
						cout << "next previous dont match nextid_boundary previd_boundary" << endl;
						cout << " heid " << it->id;
						cout << " nextid " << it->nextid << " nextid_boundary " << it->nextid_boundary;
						cout << " previd " << it->previd << " previd_boundary " << it->previd_boundary << endl;
						exit(-1);
					}
				}
				if (it->previd != -1)
				{
					if (it->previd_boundary != it->previd)
					{
						cout << "next previous dont match nextid_boundary previd_boundary" << endl;
						cout << " heid " << it->id;
						cout << " nextid " << it->nextid << " nextid_boundary " << it->nextid_boundary;
						cout << " previd " << it->previd << " previd_boundary " << it->previd_boundary << endl;
						exit(-1);
					}
				}
			}
			else
			{
				if (it->boundary_index != -1)
				{
					cout << " error in update boundary - wrong inside boundary_index" << endl;
					cout << " heid" << it->id << " boundary_index " << it->boundary_index << endl;
					exit(-1);
				}
			}
		}
	}

	//cout << "AFTER second set of initialization in update boundary"<<endl;
	/****************************************************************************/
	/********************use this only in validation steps **********************/
	/****************************************************************************/
	/*for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		
		int optype = he[heidtoindex[it->opid]].type;
		//cout << "Here 0"<<endl;
		//cout <<"id : "<< it->id <<" type is "<< it->type << " opid :  " <<it->opid<< " opidtype is "  << optype <<endl;
		if ((it->type == 1 && optype != 2) || (it->type == 2 && optype != 1) || (it->type == -1) || (it->type == 3 && optype != 0) || (it->type == 0 && optype != 3))
		{
			cout << "id is" << it->id << "type is" << it->type << " opid id  " << it->opid << " wrong opidtype " << optype << endl;
			exit(-1);
		}
		//cout << it->n[2] << "n[2] it is ---???" <<endl;
		if (it->nextid != -1)
		{ //} && it->previd==-1)  { //this and next
			int nextindex = heidtoindex[it->nextid];

			if (he[nextindex].previd == -1)
			{
				cout << " it->id " << it->id << "it->nextid" << it->nextid << "nextindex" << nextindex << endl;
				cout << "wrong g.he[nextindex].previd in update boundary edge" << it->id << " he[nextindex].previd " << he[nextindex].previd << endl;
				exit(-1);
			}
		}
		if (it->previd != -1)
		{ //} && it->previd!=-1)  { //this and next
			int previndex = heidtoindex[it->previd];

			if (he[previndex].nextid == -1)
			{
				cout << "it->previd" << it->previd << "previndex" << previndex << endl;
				cout << "wrong g.he[previndex].nextid in update boundaryedge" << it->id << " he[previndex].nextid " << he[previndex].nextid << endl;
				exit(-1);
			}
		}
	}*/
	/*for (vector<int>::iterator it = boundary.begin(); it != boundary.end(); ++it)
	{
		
		//if ((is_boundary(it->id))>0 && (is_vboundary(it->vout)>0)) { v[vidtoindex[it->vout]].heboundaryinid=it->id; }
		cout << "heid" << *it << " next " << he[heidtoindex[*it]].nextid << " prev " << he[heidtoindex[*it]].previd << endl;
		cout << "vin " << he[heidtoindex[*it]].vin << "vout " << he[heidtoindex[*it]].vout <<endl;
		//v[vidtoindex[it->vin]].hein.push_back(*it);
	}*/

	//TEMP DOUBLE CHECK
	
	// for (vector<int>::iterator ht = boundary.begin(); ht != boundary.end(); ++ht)
	// {
	// 	cout << "on boundary" <<endl;
	// 	cout << "id " << *ht << " next id " << he[heidtoindex[*ht]].nextid_boundary << " prev id " << he[heidtoindex[*ht]].previd_boundary << std::endl;
	// 	//he[heidtoindex[*ht]].previd_boundary=he[heidtoindex[*ht]].previd;
	// }
	update_normals();
	update_excluder_top();
	Nsurf = boundary.size();

	// Nboundary is the number of boundary loops (holes/open edges). The moves
	// keep it up to date incrementally, but a restart file does not store it
	// and some moves only adjust it approximately, so recount it here from
	// the boundary links. A closed structure counts as 1, the value
	// initialize() starts from. Left unchanged if the links are incomplete.
	int nloops = count_boundary_loops();
	if (nloops >= 0)
		Nboundary = (nloops > 0) ? nloops : 1;
}

/* Number of boundary loops, found by following nextid_boundary around every
 * boundary halfedge; -1 if a link is missing or does not close. */
int System::count_boundary_loops()
{
	std::set<int> seen;
	int nloops = 0;
	for (vector<int>::iterator it = boundary.begin(); it != boundary.end(); ++it)
	{
		if (seen.count(*it))
			continue;
		int x = *it;
		int steps = 0;
		do
		{
			seen.insert(x);
			x = he[heidtoindex[x]].nextid_boundary;
			if (x < 0 || heidtoindex[x] < 0 || ++steps > Nhe)
				return -1;
		} while (x != *it);
		nloops++;
	}
	return nloops;
}

int System::is_vboundary(int vid)
{ // 1 if
	for (vector<int>::iterator it = boundaryv.begin(); it != boundaryv.end(); ++it)
	{
		if (*it == vid)
			return 1;
	}
	return -1;
}

int System::is_bond_vboundary(int vid)
{
	for (vector<int>::iterator it = boundaryvbond.begin(); it != boundaryvbond.end(); ++it)
	{
		if (*it == vid)
			return 1;
	}
	return -1;
}
int System::is_boundary(int heid0)
{ // it is on the boundary if it has no next prevoius
	int heindex0 = heidtoindex[heid0];
	//int opindex0=heidtoindex[he[heindex0].opid);
	if (he[heindex0].nextid == -1 || he[heindex0].previd == -1)
	{ // on boundary
		//cout << " he " << heid0 << " on boundary " ;
		return 1;
	}
	//cout << " in is_boundary normal is " << he[heindex0].n[0] << " " <<endl;
	return -1; // not on boundary
}

int System::is_bond_in_boundary(int heid0)
{ // it is on the boundary if it has no next prevoius
	if (heid0 == -1)
	{
		cout << "id does not exist !!!!!!! in is_bond_in_boundary " << endl;
		exit(-1);
	}
	int heindex0 = heidtoindex[heid0];
	//int opindex0=heidtoindex[he[heindex0].opid);
	//cout<<"in Is_bond_boundary) for edge heid0 "<<heid0 << endl;
	//cout<<"he[heindex0].nextid" << he[heindex0].nextid << "and  he[heindex0].previd " << he[heindex0].previd <<endl

	if (he[heindex0].nextid == -1 && he[heindex0].previd != -1)
	{ // not on boundary
		//cout << " he " << heid0 << " is bond_in boundary " ;
		//cout << "now return he[heindex0].vin" << he[heindex0].vin <<endl;
		return (he[heindex0].vin);
	}

	//cout << " in is_boundary normal is " << he[heindex0].n[0] << " " <<endl;
	return -1; // on boundary
}

int System::is_bond_out_boundary(int heid0)
{ // it is on the boundary if it has no next prevoius
	if (heid0 == -1)
	{
		cout << "id does not exist !!!!!!! in is_bond_out_boundary " << endl;
		exit(-1);
	}
	int heindex0 = heidtoindex[heid0];
	//int opindex0=heidtoindex[he[heindex0].opid);
	if (he[heindex0].nextid != -1 && he[heindex0].previd == -1)
	{ // not on boundary
		//cout << " he " << heid0 << " not on boundary " ;
		return he[heindex0].vout;
	}
	//cout << " in is_boundary normal is " << he[heindex0].n[0] << " " <<endl;
	return -1; // on boundary
}

int System::no_bond_boundary(int heid0)
{ // it is on the boundary if it has no next prevoius
	int heindex0 = heidtoindex[heid0];
	//int opindex0=heidtoindex[he[heindex0].opid);
	if ((he[heindex0].nextid == -1 && he[heindex0].previd == -1))
	{ // not on boundary
		//cout << " he " << heid0 << " not on boundary " ;
		return 1;
	}
	//cout << " in is_boundary normal is " << he[heindex0].n[0] << " " <<endl;
	return -1; // on boundary
}

int System::is_same_triangle(int heid0, int heid1)
{
	if (heid0 == heid1)
		return 1;
	int heindex0 = heidtoindex[heid0];
	if (heid1 == he[heindex0].opid)
		return 1;
	int heopindex0 = heidtoindex[he[heindex0].opid];
	int opnextid = he[heopindex0].nextid;
	int opprevid = he[heopindex0].previd;
	if (opnextid != -1)
	{
		if (heid1 == opnextid)
			return 1;
		if (heid1 == he[heidtoindex[opnextid]].opid)
			return 1;
	}
	if (opprevid != -1)
	{
		if (heid1 == opprevid)
			return 1;
		if (heid1 == he[heidtoindex[opprevid]].opid)
			return 1;
	}
	return -1;
}

int System::not_cross_edge(int heid0, int heid1)
{
	int heindex0 = heidtoindex[heid0];
	int heindex1 = heidtoindex[heid1];
	int heopindex0 = heidtoindex[he[heindex0].opid];
	int heopindex1 = heidtoindex[he[heindex1].opid];

	int nextindex0 = heidtoindex[he[heopindex0].nextid];
	int previndex1 = heidtoindex[he[heopindex1].previd];
	int nextindex1 = heidtoindex[he[heopindex1].nextid];
	int previndex0 = heidtoindex[he[heopindex0].previd];

	if (he[nextindex0].opid == he[previndex1].id)
	{ //cout <<"cross1" << endl;
		return -1;
	}
	if (he[nextindex1].opid == he[previndex0].id)
	{ //cout <<"cross2" << endl;
		return -1;
	}
	//cout << "no cross" <<endl;
	return 1;
}

int System::next_open_wedge(int heid0)
{
	//cout <<" in next_open_wedge"<<endl;

	if (Nhe < 10)
	{
		return -1;
	}

	int heindex_prev = heidtoindex[heid0]; // this edge
	if (he[heindex_prev].nextid != -1)
	{
		return -1;
	}
	if (he[heindex_prev].previd != -1)
	{
		return -1;
	}
	int vindex0 = vidtoindex[he[heindex_prev].vout];
	//if (v[vindex0].doubleboundary!=-1) { return -1;}  // sould not be double surf
	if (v[vindex0].hein.size() < 4)
	{
		return -1;
	} //  not the spike vertices
	int opid_prev = he[heindex_prev].opid;
	int heidnext = -1;
	heidnext = he[heindex_prev].nextid_boundary;

	/*for (vector<int>::iterator it = v[vindex0].hein.begin(); it != v[vindex0].hein.end(); ++it)
	{
		int opid0 = he[heidtoindex[*it]].opid; // becaus it looks at hein
		//cout << "in next open wedge, opid is "<< opid0<<endl;
		if (is_boundary(opid0) > 0 && he[heidtoindex[opid0]].previd == -1)
		{
			heidnext = opid0;
		} // find the one that doesn't have previd !!! there should be just one!
	}*/
	//cout << "in next open wedge, heidnext "<< heidnext<<endl;
	if (heidnext == -1)
	{
		cout << " in get_next_wedge! error no nextid_boundary" << endl;
		exit(-1);
	}

	int heindex_next = heidtoindex[heidnext];
	if (he[heindex_next].nextid != -1)
	{
		return -1;
	} // next should not be bound
	// temp double check
	if (he[heindex_prev].vout != he[heindex_next].vin)
	{
		cout << "Wrong System vin vout in next_open wedge " << endl;
		exit(-1);
	}

	double cangle = dot(he[heidtoindex[opid_prev]].hevec, he[heindex_next].hevec) / (he[heidtoindex[opid_prev]].l * he[heindex_next].l);
	//temp check
	if (cangle > 1)
	{
		cout << "in next_open_wedge" << endl;
		exit(-1);
	}
	//cout << "cangle" <<cangle<<endl;
	if (cangle > .2 && not_cross_edge(he[heindex_prev].id, he[heindex_next].id) > 0) // do we need not cross wedge?
	{
		return heidnext;
	}

	return -1;
}

int System::pre_open_wedge(int heid0)
{
	if (Nhe < 10)
	{
		return -1;
	}

	int heindex_next = heidtoindex[heid0]; // this edge
	if (he[heindex_next].previd != -1)
	{
		return -1;
	}
	//temp double check
	if (he[heindex_next].nextid != -1)
	{
		return -1;
	}
	int vindex0 = vidtoindex[he[heindex_next].vin];
	//if (v[vindex0].doubleboundary!=-1) { return -1;}  // sould not be double surf
	if (v[vindex0].hein.size() < 4)
	{
		return -1;
	} //  not the spike vertices

	int heidprev = -1;
	heidprev = he[heindex_next].previd_boundary;
	/* 
	for (vector<int>::iterator it = v[vindex0].hein.begin(); it != v[vindex0].hein.end(); ++it)
	{
		//find prev
		if (is_boundary(*it) > 0 && he[heidtoindex[*it]].nextid == -1)
		{
			heidprev = *it;
		} // find the one that doesn't have previd !!! there should be just one!
	}
	*/
	//cout << "in pre open wedge, heidprev "<< heidprev<<endl;
	if (heidprev == -1)
	{
		cout << " in get_pre_wedge! error no previd_boundary" << endl;
		exit(-1);
	}

	int heindex_prev = heidtoindex[heidprev];
	int opid_prev = he[heindex_prev].opid;
	if (he[heindex_prev].previd != -1)
	{
		return -1;
	} // prev should not be bound to prev
	// temp double check
	if (he[heindex_prev].vout != he[heindex_next].vin)
	{
		cout << "Wrong System vin vout in next_open wedge " << endl;
		exit(-1);
	}

	double cangle = dot(he[heidtoindex[opid_prev]].hevec, he[heindex_next].hevec) / (he[heidtoindex[opid_prev]].l * he[heindex_next].l);
	//temp check
	if (cangle > 1)
	{
		cout << "in pre_open_wedge" << endl;
		exit(-1);
	}
	//cout << "cangle" <<cangle<<endl;
	if (cangle > .2 && not_cross_edge(he[heindex_prev].id, he[heindex_next].id) > 0) // do we need not cross wedge?
	{
		return heidprev;
	}

	return -1;
}

int System::open_wedge(int heid0, int *flag) // ised in add_monomer_dimer
{
	//if (Nhe<21) { return -1;}
	int heindex0 = heidtoindex[heid0]; // this edge
	int heindex1;
	int opid0 = he[heindex0].opid;
	double *tempvec = new double[3];
	//cout << " in open_wedge _ checking heid0 " << heid0  << " heindex0 is "<< heindex0 <<endl;
	//int nb=he[heindex0].boundary_index;
	for (vector<int>::iterator it = boundary.begin(); it != boundary.end(); ++it)
	{
		if ((*it != heid0) && (*it != opid0))
		{								 // other boundary edges
			heindex1 = heidtoindex[*it]; // iterating on boundary edges
			//cout << " in open_wedge *it is " << *it << endl;
			//cout << "heindex0 is " << heindex0 << endl;
			//cout << "heindex1 is " << heindex1 <<endl;

			if (he[heindex0].vout == he[heindex1].vin && connected(he[heindex0].vin, he[heindex1].vout) < 0)
			{
				subvec(v[vidtoindex[he[heindex0].vin]].co, v[vidtoindex[he[heindex1].vout]].co, tempvec);
				//cout << "norm(tempvec " << norm(tempvec) <<endl;
				if (norm(tempvec) < l0[1] * 1.5 && not_cross_edge(he[heindex0].id, he[heindex1].id) > 0)
				{
					//cout << " not connected first"<<endl;
					//cout << "connection is at edge " << heindex0 << " at " << he[heindex0].vout << endl;
					//cout << "it is shared with edge " << heindex1 << " at " << he[heindex1].vin <<endl;
					//cout << "other end of edge " << heindex0 << " is " << he[heindex0].vin << endl;
					//cout << "other end of edge " << heindex1 << " is " << he[heindex1].vout <<endl;
					*flag = -1;
					delete[] tempvec;
					return *it;
				}
			}
			if (he[heindex0].vin == he[heindex1].vout && connected(he[heindex0].vout, he[heindex1].vin) < 0)
			{
				subvec(v[vidtoindex[he[heindex0].vout]].co, v[vidtoindex[he[heindex1].vin]].co, tempvec);
				if (norm(tempvec) < l0[1] * 1.5 && not_cross_edge(he[heindex1].id, he[heindex0].id) > 0)
				{
					//cout << " not connected second"<<endl;
					//cout << "connection is at " << he[heindex0].vout << endl;
					*flag = 1;
					delete[] tempvec;
					return *it;
				}
			}
		}
	}

	//cout << " no open wedge returning -1" <<endl;
	*flag = 0;
	delete[] tempvec;
	return -1;
}

int System::next_connected_boundary(int vid0, int vid1)
{
	/*for (vector<VTX>::iterator it = v.begin() ; it != v.end(); ++it) {
		
		if (vid0!=it->vid && vid1!=it->vid) {
			if (connected(vid0,it->vid)>0 && connected(vid1,it->vid)>0) {
				return it->vid;
			}
		}

	}*/

	for (vector<int>::iterator it = boundary.begin(); it != boundary.end(); ++it)
	{
		int heindex0 = heidtoindex[*it];
		if (he[heidtoindex[he[heindex0].nextid_boundary]].vout == vid0 && he[heidtoindex[he[heindex0].previd_boundary]].vin == vid1)
			return 1;
		if (he[heidtoindex[he[heindex0].nextid_boundary]].vout == vid1 && he[heidtoindex[he[heindex0].previd_boundary]].vin == vid0)
			return 1;
	}
	return -1;
}
int System::connected(int vid0, int vid1)
{
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		if ((it->vin == vid0 && it->vout == vid1) || (it->vout == vid0 && it->vin == vid1))
		{
			return (it->id);
		}
	}
	return -1;
}

int System::connectedH(int heid0, int heid1)
{
	if (he[heidtoindex[heid0]].vin == he[heidtoindex[heid1]].vin)
		return -1;
	if (he[heidtoindex[heid0]].vout == he[heidtoindex[heid1]].vin)
		return -1;
	if (he[heidtoindex[heid0]].vout == he[heidtoindex[heid1]].vout)
		return -1;
	if (he[heidtoindex[heid0]].vin == he[heidtoindex[heid1]].vout)
		return -1;
	return 1;
}

void System::add_vertex(double *xyz)
{
	VTX *vtxi;
	vtxi = new VTX;
	if (debug_vindex==1){
		std::cout << "ADDING VERTEX: vid=" << Nvlast << std::endl;
	}
	vtxi->vid = Nvlast;
	vtxi->co[0] = xyz[0];
	vtxi->co[1] = xyz[1];
	vtxi->co[2] = xyz[2];
	//vtxi->hesurfinid=-1;
	vtxi->heboundaryoutid = -1;
	vtxi->heboundaryoutid2 = -1;
	//vtxi->fusion_vid=-1;
	vtxi->doubleboundary = -1;
	vidtoindex[Nvlast] = Nv;
	v.push_back(*vtxi);

	Nv++;
	Nvlast++;
	delete vtxi;
}

int System::delete_vertex(int vid0)
{

	int vindex0 = vidtoindex[vid0];

	v.erase(v.begin() + vindex0);
	vidtoindex[vid0] = -1;
	Nv--;
	// drop it from the other vertices' neighbor lists, which would otherwise
	// keep a dangling id until their next update_neigh_vertex
	for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
		it->vneigh.erase(std::remove(it->vneigh.begin(), it->vneigh.end(), (int)vid0), it->vneigh.end());

	return 1;
}

int System::remove_neigh(int vid0, int removevid)
{
	int vindex0 = vidtoindex[vid0];
	int counter = -1;
	if (v[vindex0].vneigh.size() == 0)
	{
		cout << " has no neighbor in remove neigh for " << vid0 << endl;
		exit(-1);
	}
	for (vector<int>::iterator it = v[vindex0].vneigh.begin(); it != v[vindex0].vneigh.end(); ++it)
	{
		if (*it == removevid)
		{
			counter = distance(v[vindex0].vneigh.begin(), it);
		}
	}
	if (counter != -1)
	{
		v[vindex0].vneigh.erase(v[vindex0].vneigh.begin() + counter);
	}
	else
	{
		cout << " not found neigh in remove neigh" << endl;
		exit(-1);
	}
	return 1;
}

int System::delete_edge(int heid0)
{
	//cout << "IN DELETE EDGE " <<endl;

	int heindex0 = heidtoindex[heid0]; //this edge
	if (is_boundary(heid0) < 0)
	{
		cout << " edge is not on boundary, cannot remove" << endl;
		cout << " edge " << heid0 << " next is " << he[heindex0].nextid << " previous is " << he[heindex0].previd << endl;
		exit(-1);
		return 0;
	}
	//cout << " heidtoindex[he[heindex0].opid); " << heidtoindex[he[heindex0].opid);
	int opid0 = he[heindex0].opid;
	int opindex0 = heidtoindex[opid0]; //opposite edge
	//cout << "deleting opposite edge id "<< opid0 << " with opindex "<<heidtoindex[opid0]<<endl;
	
    //std::cout << "Deleting edges " << heid0 << " and " << opid0 << std::endl;
    //std::cout << "heid vout: " << he[heindex0].vout << " opid vout: " << he[opindex0].vout << std::endl; 
	

	if (opindex0 > heindex0)
	{
		he.erase(he.begin() + opindex0);
		he.erase(he.begin() + heindex0);
		//cout <<" both removed" <<endl;
	}
	else
	{
		he.erase(he.begin() + heindex0);
		he.erase(he.begin() + opindex0);
		//cout <<" both removed" <<endl;
	}
	//cout << "he.size() is " << he.size() <<endl;
	heidtoindex[heid0] = -1;
	heidtoindex[opid0] = -1;
	Nhe--;
	Nhe--;
	//cout << " in delete edge Nhe is " << Nhe <<endl;
	
    for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
    {
        //std::cout << "it->vout: " << it->vout << std::endl;
        int vout_in_v = 0;
        for (vector<VTX>::iterator it2 = v.begin(); it2 != v.end(); ++it2){
            //std::cout << "it2->vid: " << it2->vid << std::endl;
            if(it->vout==it2->vid) vout_in_v = 1;
        }
        if (vout_in_v==0){
            std::cout << "WARNING: in delete_edge, vout (" << it->vout << ") is not in the vextex id list!" << std::endl;
            //exit(-1);
        }
    }
	

	return 1;
}

void System::add_half_edge_type(int vin0, int vout0, int etype, int b_index)
{
	if (vin0 >= Nvlast || vout0 >= Nvlast)
	{
		cout << "ERROR in update_half_type , Nvlast vin0 is " << vin0 << " vout0 is " << vout0 << endl;
		exit(-1);
	}
	else if (vin0 < 0 || vout0 < 0)
	{
		cout << "ERROR in update_half_type , vin0 vout0" << endl;
		exit(-1);
	}
	HE *newhei;
	//HE *newheo;
	newhei = new HE;
	he.push_back(*newhei);
	if(vout0==-1){
		std::cout << "Error: vout index is -1!" << std::endl;
		exit(-1);
	}
	he_initialize(Nhe, Nhelast, vin0, vout0, etype, b_index);
	Nhe++;
	Nhelast++;
	delete newhei;
}

int System::add_edge_type(int vin0, int vout0, int etype)
{
	int b_index = -1;
	if (vin0 >= Nvlast || vout0 >= Nvlast)
	{
		cout << "ERROR in add_edge_type , Nvlast vin0 is" << vin0 << " vout0 is " << vout0 << endl;
		exit(-1);
	}
	else if (vin0 < 0 || vout0 < 0)
	{
		cout << "ERROR in add_edge_type, vin0 vout0" << endl;
		exit(-1);
	}

	HE *newhei;
	HE *newheo;
	newhei = new HE;
	he.push_back(*newhei);
	if(vout0==-1){
		std::cout << "Error: vout index is -1!" << std::endl;
		exit(-1);
	}
	he_initialize(Nhe, Nhelast, vin0, vout0, etype, b_index);
	//heidtoindex[Nhelast]=Nhe;
	Nhe++;
	Nhelast++;
	//now add opposite edge
	int optype = -1;
	if (etype == 0)
	{
		optype = 3;
	}
	else if (etype == 3)
	{
		optype = 0;
	}
	if (etype == 1)
	{
		optype = 2;
	}
	else if (etype == 2)
	{
		optype = 1;
	}
	if (optype == -1)
	{
		cout << "etype is " << etype << "optype in add edge " << optype << endl;
		exit(-1);
	}
	newheo = new HE;
	he.push_back(*newheo);
	if(vout0==-1){
		std::cout << "Error: vout index is -1!" << std::endl;
		exit(-1);
	}
	he_initialize(Nhe, Nhelast, vout0, vin0, optype, b_index);
	//heidtoindex[Nhelast]=Nhe;
	Nhe++;
	Nhelast++;
	he[Nhe - 1].opid = he[Nhe - 2].id;
	he[Nhe - 2].opid = he[Nhe - 1].id;

	delete newhei;
	delete newheo;
	return 1;
}

int System::opposite_edge(int heid0)
{
	int heindex0 = heidtoindex[heid0];
	int hevin = he[heindex0].vin;
	int hevout = he[heindex0].vout;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		if (it->vin == hevout && it->vout == hevin)
		{
			return it->id;
		}
	}
	cout << " No opposite  Invalid System" << endl;
	exit(-1);
}

void System::set_prev_next(int heid0, int previd0, int nextid0)
{
	//Set the adjacent "previous" and "next" ids of half-edge heid0
	int heindex = heidtoindex[heid0];
	//cout << "heindex" <<endl;
	if ((previd0 != -1) && (nextid0 != -1))
	{
		int nextindex = heidtoindex[nextid0];
		int previndex = heidtoindex[previd0];
		//cout << "he[heindex].vout" << he[heindex].vout << " he[nextindex].vin " << he[nextindex].vin << " he[heindex].vin " <<  he[heindex].vin  << " he[previndex].vout "  << he[previndex].vout << endl;
		if ((he[heindex].vout != he[nextindex].vin) || (he[heindex].vin != he[previndex].vout) || (he[previndex].vin != he[nextindex].vout))
		{
			cout << " WRONG VIN VOUT IN SET_PREV_NEXT" << endl;
			exit(-1);
		}
	}
	he[heindex].nextid = nextid0;
	he[heindex].previd = previd0;

	he[heindex].boundary_index = -1;
	he[heindex].nextid_boundary = -1;
	he[heindex].previd_boundary = -1;
}

void System::set_prev_next_boundary(int previd0, int nextid0)
{

	if ((is_boundary(previd0) < 0) || (is_boundary(nextid0) < 0))
	{
		cout << " wrong in set prev next boundary" << endl;
		int previndex0 = heidtoindex[previd0];
		cout << "he[previndex0].previd" << he[previndex0].previd << " he[previndex0].nextid " << he[previndex0].nextid << endl;
		int nextindex0 = heidtoindex[nextid0];
		cout << "he[nextindex0].previd" << he[nextindex0].previd << " he[nextindex0].nextid " << he[nextindex0].nextid << endl;
		exit(-1);
	}

	int nextindex = heidtoindex[nextid0];
	int previndex = heidtoindex[previd0];
	//cout << "he[heindex].vout" << he[heindex].vout << " he[nextindex].vin " << he[nextindex].vin << " he[heindex].vin " <<  he[heindex].vin  << " he[previndex].vout "  << he[previndex].vout << endl;
	if ((he[previndex].vout != he[nextindex].vin))
	{
		cout << " WRONG VIN VOUT IN SET_PREV_NEXT_BOUNDARY" << endl;
		exit(-1);
	}
	if ((he[previndex].boundary_index != he[nextindex].boundary_index))
	{
		cout << " WRONG boundary index in set prev next boundary" << endl;
		exit(-1);
	}

	he[previndex].nextid_boundary = nextid0;
	he[nextindex].previd_boundary = previd0;
}

int System::get_prev_next(int heid0, int *previd0, int *nextid0)
{

	int heindex0 = heidtoindex[heid0];
	int hevin = he[heindex0].vin;
	int hevout = he[heindex0].vout;
	//cout << " hevin is " << hevin << " hevout is " << hevout <<endl;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		//cout << " in get_prev_next heid id " << it->id <<endl;
		//cout << " it->vin is " << it->vin << " it->vout is " << it->vout <<endl;
		if (it->id != heid0)
		{
			if (it->vin == hevout && it->nextid != -1 && it->vout != hevin)
			{ // if next has next
				*nextid0 = it->id;
				*previd0 = it->nextid;
				return 1;
			}
			else if (it->vout == hevin && it->previd != -1 && it->vin != hevout)
			{ //if prev has prev
				*previd0 = it->id;
				*nextid0 = it->previd;
				return 1;
			}
			else if (it->vin == hevout)
			{
				for (vector<HE>::iterator secondit = he.begin(); secondit != he.end(); ++secondit)
				{
					if (secondit->id != it->id && secondit->id != heid0)
					{
						if (it->vout == secondit->vin && secondit->vout == hevin)
						{
							*nextid0 = it->id;
							*previd0 = secondit->id;
							return 1;
						}
					}
				}
			}
		}
	}
	return -1;
}

double System::add_dimer(int heid0, gsl_rng *r, int et1, int et2 , double *distance_vector)
{ // adds the dimer if it  has no next prev
	if (heid0 >= Nhelast)
	{
		cout << " in add_dimer ERROR\n";
		exit(-1);
	}
	double *newv = new double[3];
	double *tempv1 = new double[3];
	double *tempv2 = new double[3];
	
	
	double success = 1;
	int heindex0 = heidtoindex[heid0];

	int nextboundary = he[heindex0].nextid_boundary;
	int prevboundary = he[heindex0].previd_boundary;

	
	if (is_boundary(heid0) < 0)
	{
		cout << " he is not on boundary " << endl;
		delete[] newv;
		delete[] tempv1;
		delete[] tempv2;
		return -1;
	} 
	 
	if (he[heindex0].nextid != -1 || he[heindex0].previd != -1)
	{
		cout << "one end ins connected cannot add dimer" << endl;
		exit(-1);
	}
	//read boundary_index and update it for heid and added halfedges
	int bi = he[heindex0].boundary_index;

	//find the eqy=uilibrium point of new dimer XXXX
	//cout << " in add_dimer" <<endl;
	int dov = new_vertex_edge(heindex0, tempv1, et1);
    if(dov==-1) return -1;
	//double d=new_vertex_edge_and_move(heindex0, newv, et1,r);
	
	
	//double d=move_p(xi, tempv1, newv, r);
	double d=move_p_gaussian(xi,tempv1, newv, r);
	//subvec(tempv1,newv,distance_vector);
	//cout << "now move it" <<endl;
	//double d=move_p_gaussian_axes(heindex0,xi,tempv1, newv, r, distance_vector); //  also return the projections in each direction  for calculation of vp in detailed balance

	if (check_overlap_centerv(newv) < 0)
	{
		//cout << "overalp in adding vertex! \n \n" ;
		delete[] newv;
		delete[] tempv1;
		delete[] tempv2;
		return -1;
	}

	addvec(v[vidtoindex[he[heindex0].vin]].co, newv, tempv1);
	multvec(tempv1, .5, tempv2);

	if (check_overlap_centerh(tempv2) < 0)
	{
		//cout << "overalp in adding edge dimer! \n \n" ;
		delete[] newv;
		delete[] tempv1;
		delete[] tempv2;
		return -1;
	}

	addvec(v[vidtoindex[he[heindex0].vout]].co, newv, tempv1);
	multvec(tempv1, .5, tempv2);
	if (check_overlap_centerh(tempv2) < 0)
	{
		//cout << "overalp in adding edge dimer! \n \n" ;
		delete[] newv;
		delete[] tempv1;
		delete[] tempv2;
		return -1;
	}
	//}
	add_vertex(newv);

	//cout << " add_dimer after adding a vertex Nhe is   " << Nhe << " Nv is " << Nv <<endl;
	delete[] newv;
	delete[] tempv1;
	delete[] tempv2;
	//delete[] tempv;
	//cout << " in add_dimer add_vertex added a new VTX to v \n " ;
	//cout << "in add_dimer "<<endl;
	//cout<< "g.he[hei].vout is "<< he[heindex0].vout <<endl;
	//int hevout= vidtoindex[he[heindex0].vout];
	//int hevin= vidtoindex[he[heindex0].vin];

	//cout <<" vertex added"<< "Nvlast  is " << Nvlast << endl;
	success = add_edge_type(he[heindex0].vout, Nvlast - 1, et1);

	if (success < 1)
	{
		cout << " add_dimer not successfule deleteing vertex  " << Nhe << " Nv is " << Nv << endl;
		delete_vertex(v[Nv - 1].vid);
		//exit(-1);
		return -1;
	}
	success = add_edge_type(Nvlast - 1, he[heindex0].vin, et2);
	if (success < 1)
	{
		cout << " add_dimer not successfule deleteing edge and vertex  " << Nhe << " Nv is " << Nv << endl;
		delete_edge(he[heidtoindex[Nhelast - 1]].id);
		delete_vertex(Nvlast - 1);
		return -1;
	}
	//cout << " add_dimer after adding a vertex Nhe is   " << Nhe << " Nv is " << Nv <<endl;
	update_half_edge(heid0);
	for (int t = 1; t < 4; t++)
	{
		update_half_edge(Nhelast - t);
	}
	set_prev_next(heid0, Nhelast - 2, Nhelast - 4);
	set_prev_next(Nhelast - 4, heid0, Nhelast - 2);
	set_prev_next(Nhelast - 2, Nhelast - 4, heid0);

	//cout << " in add_dime opid of he[Nhe-1]" << he[Nhe-1].id <<" is " << he[Nhe-1].opid<<endl;
	//cout << "he[heidtoindex[he[Nhe-1].opid)].opid " << he[heidtoindex[he[Nhe-1].opid)].opid <<endl;
	//cout << " in add_dime opid of he[Nhe-3]" << he[Nhe-3].id <<" is " << he[Nhe-3].opid<<endl;
	//cout << "he[heidtoindex[he[Nhe-3].opid)].opid " << he[heidtoindex[he[Nhe-3].opid)].opid <<endl;
	//cout << " set prevoius next (heid0) " << heid0 << he[Nhe-2].id <<he[Nhe-4].id <<endl;

	he[heidtoindex[Nhelast - 1]].boundary_index = bi;
	he[heidtoindex[Nhelast - 3]].boundary_index = bi;
	set_prev_next_boundary(prevboundary, Nhelast - 1);
	set_prev_next_boundary(Nhelast - 3, nextboundary);
	set_prev_next_boundary(Nhelast - 1, Nhelast - 3);
	//cout << " in add_dimer update boundary " << endl;
	update_boundary();
	update_neigh_vertex(Nvlast - 1);
	//update
	/*int vindex0=vidtoindex[Nvlast-1];
	if (v[vindex0].vneigh.size() > 0)
	{
		for (vector<int>::iterator it = v[vindex0].vneigh.begin(); it != v[vindex0].vneigh.end(); ++it)
		{	
			update_neigh_vertex(*it);
		}
	}*/
	if (success>0) success=d;
	//cout << "dimer added in G.add_dimer" <<endl;
	return success;
}

int System::force_add_dimer(int heid0, double *newv, int typenext, int typeprev)
{ // adds the dimer if it  has no next prev
	if (heid0 >= Nhelast)
	{
		cout << " in add_dimer ERROR\n";
		exit(-1);
	}
	//double *newv=new double[3];
	double *tempv1 = new double[3];
	double *tempv2 = new double[3];
	int success = 1;
	int heindex0 = heidtoindex[heid0];
	//cout << newv[0]<<endl;
	//exit(-1);
	cout << "heindex0" << heindex0 << endl;
	if (is_boundary(heid0) < 0)
	{
		delete[] tempv1;
		delete[] tempv2;
		return -1;
	} //cout << " he is not on boundary " <<endl; return 0;}

	add_vertex(newv);

	//cout << " add_dimer after adding a vertex Nhe is   " << Nhe << " Nv is " << Nv << endl;
	delete[] tempv1;
	delete[] tempv2;
	//delete[] tempv;
	//cout << " in add_dimer add_vertex added a new VTX to v \n " ;
	//cout << "in add_dimer "<<endl;
	//cout<< "g.he[hei].vout is "<< he[heindex0].vout <<endl;
	//int hevout= vidtoindex[he[heindex0].vout];
	//int hevin= vidtoindex[he[heindex0].vin];

	success = add_edge_type(he[heindex0].vout, v[vidtoindex[Nvlast - 1]].vid, typenext);
	if (success < 0)
	{
		cout << "ERROR" << endl;
		exit(-1);
	}

	//if (success<1) {
	//cout << " add_dimer not successfule deleteing vertex  " << Nhe << " Nv is " << Nv <<endl;
	//elete_vertex(v[Nv-1].vid);
	//exit(-1);
	//return -1;
	//}
	success = add_edge_type(v[vidtoindex[Nvlast - 1]].vid, he[heindex0].vin, typeprev);
	if (success < 0)
	{
		cout << "ERROR" << endl;
		exit(-1);
	}
	//if (success<1) {
	//cout << " add_dimer not successfule deleteing edge and vertex  " << Nhe << " Nv is " << Nv <<endl;
	//	delete_edge(he[Nhe-1].id);
	//	delete_vertex(v[Nv-1].vid);
	//	return -1;
	//}

	set_prev_next(heid0, he[Nhe - 2].id, he[Nhe - 4].id);
	set_prev_next(he[Nhe - 4].id, heid0, he[Nhe - 2].id);
	set_prev_next(he[Nhe - 2].id, he[Nhe - 4].id, heid0);
	update_half_edge(heid0);
	update_half_edge(Nhelast - 2);
	update_half_edge(Nhelast - 4);
	update_half_edge(Nhelast - 1);
	update_half_edge(Nhelast - 3);

	//cout << " set prevoius next (heid0) " << heid0 << he[Nhe-2].id <<he[Nhe-4].id <<endl;

	update_boundary();
	return success;
}

int System::remove_dimer(int heindex0, int heindexnext0)
{
	int vi = he[heindex0].vout;
	if (he[heindexnext0].vin != vi)
	{
		cout << "remove dimer not two consequtive edges!" << endl;
		return -1;
	}
	delete_edge(he[heindex0].id);
	delete_edge(he[heindexnext0].id);
	delete_vertex(v[vi].vid);
	return 1;
}

void System::make_hexamer()
{
	/*make_triangle();
	update_boundary();
    update_normals();

	//for (int i=0; i<5; i++){ // make pentamer
	double *vco;
	new_vertex(Nhe-1,vco);
	 
	force_add_dimer(Nhe-1,vco,1,1);
	update_boundary();
    update_normals();
	cout << "1 dimer added" <<endl;
	new_vertex(Nhe-1,vco);
	force_add_dimer(Nhe-1,vco,1,0);
	update_boundary();
	update_normals();
	cout << "2 dimer added" <<endl;
	new_vertex(Nhe-1,vco);
	force_add_dimer(Nhe-1,vco,0,0);
	update_boundary();
	update_normals();
	cout << "3 dimer added" <<endl;
	new_vertex(Nhe-1,vco);
	force_add_dimer(Nhe-1,vco,1,1);
	update_boundary();
    update_normals();
	cout << "4 dimer added" <<endl;
	force_add_monomer(1,Nhe-1,1);
	update_boundary();
    update_normals();
	delete[] vco;
        //for (int rstep=0; rstep<100; rstep++){
        //    move_vertex(g,r);
		//    g.update_boundary();
            //dump_lammps_data_file(g, frame++);
        //} 
        //dump_lammps_data_file(g, frame++);
	*/
}

void System::he_initialize(int heindex, int heid0, int vin0, int vout0, int etype, int b_index)
{
	he[heindex].id = heid0;
	he[heindex].opid = -1;
	he[heindex].vin = vin0;
	he[heindex].vout = vout0;
	he[heindex].nextid = -1;
	he[heindex].previd = -1;
	he[heindex].nextid_boundary = -1;
	he[heindex].previd_boundary = -1;
	he[heindex].next_fusion_heid = -1;
	he[heindex].prev_fusion_heid = -1;
	he[heindex].next_wedge_fusion_heid = -1;
	he[heindex].prev_wedge_fusion_heid = -1;
	int vindex0 = vidtoindex[vin0];
	int vindex1 = vidtoindex[vout0];
	double *tempv = new double[3];
	subvec(v[vindex0].co, v[vindex1].co, tempv);
	he[heindex].hevec[0] = tempv[0];
	he[heindex].hevec[1] = tempv[1];
	he[heindex].hevec[2] = tempv[2];
	he[heindex].l = norm(tempv);
	he[heindex].type = etype;
	he[heindex].boundary_index = b_index;
	delete[] tempv;
	he[heindex].din = 0;
	//he[heindex].dout = 0;
	he[heindex].holo = false; // new edges start in the apo state
	heidtoindex[heid0] = heindex;
}

void System::update_edge(int heid0)
{ //hevec hecent l n
	int heindex = heidtoindex[heid0];
	int vindex0 = vidtoindex[he[heindex].vin];
	int vindex1 = vidtoindex[he[heindex].vout];
	//cout << "vindex0 " <<vindex0<<endl;
	//cout << "vindex1 " <<vindex1<<endl;

	double *tempv = new double[3];
	subvec(v[vindex0].co, v[vindex1].co, tempv);
	//cout << "tempv " << tempv[0] << " "<< tempv[1] <<" "<< tempv[2] <<endl;
	he[heindex].hevec[0] = tempv[0];
	he[heindex].hevec[1] = tempv[1];
	he[heindex].hevec[2] = tempv[2];
	he[heindex].l = norm(tempv);
	multvec(he[heindex].hevec, .5, tempv);
	he[heindex].hecent[0] = v[vindex0].co[0] + tempv[0];
	he[heindex].hecent[1] = v[vindex0].co[1] + tempv[1];
	he[heindex].hecent[2] = v[vindex0].co[2] + tempv[2];
	if (he[heindex].opid == -1)
	{
		cout << "invalid System ";
		exit(-1);
	}

	int opindex = heidtoindex[he[heindex].opid];
	//cout << "opid" <<opindex <<endl;

	if (he[opindex].opid != heid0)
	{
		cout << " opid not set  for op of edge " << heid0 << endl;
		cout << " heindex " << heindex << endl;

		for (vector<HE>::iterator it = he.begin(); it != he.end(); it++)
		{
			cout << "EDGE  " << distance(he.begin(), it) << " id " << it->id << " vin " << vidtoindex[it->vin] << "vout " << vidtoindex[it->vout] << endl;
			cout << "      opid " << it->opid << " nextid " << it->nextid << " previd " << it->previd << endl;
			cout << "      hevec " << it->hevec[0] << " " << it->hevec[1] << " " << it->hevec[2] << " l is " << it->l << endl;
			cout << "      normal " << it->n[0] << " " << it->n[1] << " " << it->n[2] << " " << endl
				 << endl;
		}
		exit(-1);
	}

	subvec(v[vindex0].co, v[vindex1].co, tempv);
	he[opindex].hevec[0] = tempv[0];
	he[opindex].hevec[1] = tempv[1];
	he[opindex].hevec[2] = tempv[2];
	he[opindex].l = norm(tempv);
	multvec(he[opindex].hevec, .5, tempv);
	addvec(v[vindex0].co, tempv, he[opindex].hecent);

	get_normal(heid0);
	get_normal(he[opindex].id);
	//now everything for
	delete[] tempv;
}

void System::update_half_edge(int heid0)
{ //hevec hecent l n
	if (heid0 == -1)
	{
		cout << " -1 as heid0 in update" << endl;
		exit(-1);
	}
	int heindex = heidtoindex[heid0];
	//if (heindex==-1)
	int vindex0 = vidtoindex[he[heindex].vin];
	int vindex1 = vidtoindex[he[heindex].vout];
	//cout << "vindex0 " << vindex0 <<endl;
	double *tempv = new double[3];
	subvec(v[vindex0].co, v[vindex1].co, tempv);
	he[heindex].hevec[0] = tempv[0];
	he[heindex].hevec[1] = tempv[1];
	he[heindex].hevec[2] = tempv[2];
	he[heindex].l = norm(tempv);
	multvec(he[heindex].hevec, .5, tempv);
	addvec(v[vindex0].co, tempv, he[heindex].hecent);

	if (he[heindex].opid == -1)
	{
		he[heindex].opid = opposite_edge(heid0);
		cout << " updateing the opposite" << endl;
	}

	delete[] tempv;
}

int System::add_monomer(int nextofnewid, int prevofnewid, int et)
{ //nextofnew prevofnew

	int heid0 = prevofnewid;
	//cout << "in add_monomer" << "heid0 is prevofnewid " << heid0 <<endl;
	int heid1 = nextofnewid;

	//cout << "in add_monomer" << "heid1 is nextofnewid " << heid1 <<endl;
	int heprevindex = heidtoindex[heid0]; // this is prev for new edge
	int henextindex = heidtoindex[heid1]; // this is going to be next of new edge

	//read boundary index and edit it for added halfedges
	int biprev = he[heprevindex].boundary_index;
	int binext = he[henextindex].boundary_index;
	if (biprev != binext)
	{
		cout << "boundary index not matching. " << endl;
		exit(-1);
	}
	//read and keep nextid_boundary and previd_boundary
	int bound_nextid = he[heprevindex].nextid_boundary;
	int bound_previd = he[henextindex].previd_boundary;

	//double check
	if ((he[heprevindex].previd != nextofnewid) || (he[henextindex].nextid != prevofnewid))
	{
		cout << "wrong chosen half edges for add monomer" << endl;
		exit(-1);
	}
	int newvin = he[heprevindex].vout;
	int newvout = he[henextindex].vin;
	double *tempv1 = new double[3];
	double *tempv2 = new double[3];
	addvec(v[vidtoindex[newvin]].co, v[vidtoindex[newvout]].co, tempv1);
	multvec(tempv1, .5, tempv2);

	if (check_overlap_centerh(tempv2) < 0)
	{
		//cout << "overalp in adding edge monomer! \n \n";
		delete[] tempv1;
		delete[] tempv2;
		return -1;
	}

	if (add_edge_type(newvin, newvout, et) < 0)
	{
		//cout << "coudnot add the edge " << endl;
		delete[] tempv1;
		delete[] tempv2;
		return -1;
	}
	update_half_edge(Nhelast - 2);
	update_half_edge(Nhelast - 1);
	update_half_edge(heid0);
	set_prev_next(Nhelast - 2, heid0, heid1);
	set_prev_next(heid1, Nhelast - 2, heid0);
	set_prev_next(heid0, heid1, Nhelast - 2);
	set_prev_next(Nhelast - 1, -1, -1);
	he[heprevindex].boundary_index = -1;
	he[henextindex].boundary_index = -1;
	he[heidtoindex[Nhelast - 1]].boundary_index = biprev;
	//cout << "in add_monomer" <<endl;

	set_prev_next_boundary(Nhelast - 1, bound_nextid);

	set_prev_next_boundary(bound_previd, Nhelast - 1);

	//cout << "in g.add_monomer , monomer added"<<endl;
	update_boundary();
	update_normals();
	delete[] tempv1;
	delete[] tempv2;
	return 1;
}

int System::force_add_monomer(int nextofnewid, int prevofnewid, int etype)
{ //nextofnew prevofnew
	int heid0 = prevofnewid;
	//cout << "in add_monomer" << "heid0 is prevofnewid " << heid0 <<endl;
	int heid1 = nextofnewid;
	//cout << "in add_monomer" << "heid1 is nextofnewid " << heid1 <<endl;
	int heprevindex = heidtoindex[heid0]; // this is prev for new edge
	int henextindex = heidtoindex[heid1]; // this is going to be next of new edge
	int newvin = he[heprevindex].vout;
	int newvout = he[henextindex].vin;

	if (add_edge_type(newvin, newvout, etype) < 0)
	{
		cout << "coudnot add the edge " << endl;
		exit(-1);
	};
	set_prev_next(Nhelast - 2, heid0, heid1);
	set_prev_next(heid1, Nhelast - 2, heid0);
	set_prev_next(heid0, heid1, Nhelast - 2);
	set_prev_next(Nhelast - 1, -1, -1);
	update_half_edge(heid0);
	update_half_edge(Nhelast - 2);
	update_half_edge(Nhelast - 1);
	//update_boundary();
	//delete[] tempv1; delete[] tempv2;
	return 1;
}
int System::add_monomer_dimer(int heid0)
{

	if (is_boundary(heid0) < 0)
	{
		cout << " cannot add not on the boundary !" << endl;
		exit(-1);
	}
	update_boundary();
	int flagprevnext;
	int xid = open_wedge(heid0, &flagprevnext);

	//cout << "heid is " << heid0 << "xid is" << xid <<endl;
	if (xid >= 0)
	{
		if (flagprevnext > 0)
		{
			//cout << " add-monomer_dimer - monomer with next" <<endl;
			add_monomer(xid, heid0, 2);
			//cout << " monomer added Nhe is " << Nhe <<endl;
			//dump_lammps_data_file(g, frame++);
		}
		else if (flagprevnext < 0)
		{
			//cout << " add-monomer with prev" <<endl;
			add_monomer(heid0, xid, 2);
			//cout << " monomer added Nhe is" << Nhe <<endl;
			//dump_lammps_data_file(g, frame++);
		}
		else
		{
			//cout << "error in main add_monomer_dimer" <<endl;
		}

		//dump_lammps_data_file(g, frame++);
		//exit(-1);
	}
	//else
	//{
	//cout << "add_dimer Nhe is " << Nhe<<endl;
	//add_dimer(heid0,r,3,3);
	//}
	return 1;
}

int System::remove_monomer_dimer(int heid0, gsl_rng *r) /* NOT USED */
{
	/*if (!(is_boundary(heid0) > 0))
	{
		cout << "not on boundary cannot remove" << endl;
		return -1;
	}
	int heindex0 = heidtoindex[heid0];																		   // index of this edge
	int heopindex0 = heidtoindex[he[heindex0].opid];														   // indexd of opposite edge
	int nextopid0 = he[heopindex0].nextid;																	   // indexd of next of opposite edge
	int prevopid0 = he[heopindex0].previd;																	   // indexd of prev of opposite edge
	int heid1 = he[heidtoindex[nextopid0]].opid;															   // now back to this side
	int heid2 = he[heidtoindex[prevopid0]].opid;															   // afetr vertex
	if (is_boundary(heid1) < 0 && is_boundary(heid2) < 0 && is_vboundary(he[heidtoindex[nextopid0]].vout) < 0) // this prevents dissociation
	{
		int x = delete_edge(heid0);
		if (x < 0)
		{
			cout << "in remove monomer" << endl;
			exit(-1);
		}
		else
		{
			set_prev_next(nextopid0, -1, -1);
			set_prev_next(prevopid0, -1, -1);
			if (true)
			{ //gsl_rng_uniform(r) < crit) {
				return 1;
			}
			else
			{
				add_monomer(nextopid0, prevopid0, 0);
				return -1;
			}
		}
	}
	else
	{

		if (is_boundary(heid1) > 0)
		{
			//cout << "\n \n TRYING DIMER REMOVAL - with its next" <<endl;
			
			int vi = he[heopindex0].vout;
			//double de=- dimer_energy( he[heidtoindex[heid0)].opid, he[heidtoindex[heid1)].opid);
			//double de=-( stretch_energy(heidtoindex[heid0))+ bend_energy(heidtoindex[heid0)));
			//de-=( stretch_energy(heidtoindex[heid1))+ bend_energy(heidtoindex[heid1)));
			//de-= bend_energy(heidtoindex[ he[heidtoindex[heid1)].nextid));
			//de-= gb*2- mu;
			//cout <<"current triangle with their opp " << endl;
			int success = delete_edge(heid0);
			update_index();
			success *= delete_edge(heid1); // next of op
			update_index();
			//double vp = 4/3.*4*atan(1.)* xi* xi* xi;
			int x = delete_vertex(vi);
			if (x < 0)
			{
				exit(-1);
			}
			else
			{
				//cout  <<"currentlt prev next of prevopid0 = " << prevopid0 << " are " <<  he[heidtoindex[prevopid0)].previd  << " and "  <<  he[heidtoindex[prevopid0)].nextid <<endl;
				//cout << "  set_prev_next(prevopid0,-1,-1); " << prevopid0 << endl;
				set_prev_next(prevopid0, -1, -1); //prev of op
				//cout  <<"after  prev next of prevopid0 = " << prevopid0 << " are " <<  he[heidtoindex[prevopid0)].previd  << " and "  <<  he[heidtoindex[prevopid0)].nextid <<endl;
				// double e2 = compute_energy();

				//cout << " de is " << de <<endl;
				//double crit = exp(-de/ T)/(2*vp);///vp; // z* K* K);
				//cout << " crit is " << crit << endl;
				if (true)
				{ //gsl_rng_uniform(r) < crit) {
					
					//cout << " crit is " << crit << endl;
					//cout << " DIMER REMOVEd" << endl;
					return 1;
				}
				else
				{
					add_dimer(prevopid0, r, 0, 0);
					return -1;
				}
			}
		}

		else if (is_boundary(heid2) > 0)
		{

			int vi = he[heopindex0].vin;
			//double de=- dimer_energy( he[heidtoindex[heid0)].opid, he[heidtoindex[heid1)].opid);

			int success = delete_edge(heid0);
			update_index();
			success *= delete_edge(heid2);
			update_index();

			//double vp = 4/3.*4*atan(1.)* xi* xi* xi;

			int x = delete_vertex(vi);
			if (x < 0 || success < 1)
			{
				exit(-1);
			}
			else
			{
				//cout << "  set_prev_next( he[heidtoindex[heid1)].opid,-1,-1);" <<  he[heidtoindex[heid1)].opid <<endl;
				// cout << " get_index( he[heidtoindex[heid1)].opid)" << heidtoindex[ he[heidtoindex[heid1)].opid) <<endl;
				set_prev_next(nextopid0, -1, -1);
				//double e2 = compute_energy();
				//double de=e2-e1;

				//double de=0;
				//cout << " de is " << de <<endl;
				//double crit = exp(-de/ T)/(2*vp);///vp;
				//cout << " de is " << de <<endl;
				//double crit = exp(-de/ T)/(2*vp* z* K* K);
				//cout << " crit is " << crit << endl;
				if (true)
				{ //gsl_rng_uniform(r) < crit) {
					//cout << " accepted crit is " << crit << endl;

				
					//cout << " DIMER REMOVED" <<endl;;
					return 1;
				}
				else
				{
					add_dimer(nextopid0, r, 0, 0);
					return -1;
				}
			}
		}
	}
	//return -1;*/
	return 1;
}

void System::move_v_epsilon(double len_move, double *pi, double *pf, gsl_rng *r)
{
	double *tempvec, *fvec;
	tempvec = new double[3];
	fvec = new double[3];

	//random direction
	randvec(tempvec, r); // random direction with unit length
	//double sigmav=.2;
	//double d = pow(xi,(1/3)) * gsl_rng_uniform(r); // length of change between 0 and xi
	double d = len_move* cbrt(gsl_rng_uniform(r)) * 2.0 / sqrt(epsilon[0]);
	//double d = xi * gsl_ran_gaussian(r, sigmav);
	//cout << " len d in move_v_epsilon " << d << endl;
	multvec(tempvec, d, fvec); // update the vector length
	addvec(fvec, pi, pf);	   // apply the position change

	delete[] tempvec;
	delete[] fvec;
}

double System::move_p(double *pi, double *pf, gsl_rng *r)
{
	double *x;//tempvec, *fvec;
	//tempvec = new double[3];
	x = new double[3];

	//random direction
	//randvec(tempvec, r); // random direction with unit length
	//double sigmav=.2;
	//double x = gsl_rng_uniform(r);
	//cout << " x is " << x << endl;
	//cout << " x^1/3 is" << cbrt(x)<<endl<<endl;
	//double d = len_v * cbrt(x); // length of change between 0 and xi
	//cout << " len d in move_p " << d << endl;
	//double d = xi * gsl_ran_gaussian(r, sigmav);
	//multvec(tempvec, d, fvec); // update the vector length

	//x[0] = l_thermal_sigma* (gsl_rng_uniform(r)-.5);
	//x[1] = l_thermal_sigma* (gsl_rng_uniform(r)-.5);

	x[0] =  l_thermal_kappa* (gsl_rng_uniform(r)-.5);
	x[1] =  l_thermal_kappa* (gsl_rng_uniform(r)-.5);


	//this is theta

	x[2] =  l_thermal_kappa* (gsl_rng_uniform(r)-.5);

	double d=norm(x);

	addvec(x, pi, pf);	   // apply the position change

	//delete[] tempvec;
	delete[] x;
	
	return d;
}


double System::move_p_gaussian(double len_v, double *pi, double *pf, gsl_rng *r)
{
	double *x;
	x = new double[3];

	double sig = gaussian_sigma;
	//cout << " sig is " <<sig<<endl;

	x[0] = gsl_ran_gaussian(r, sig);
	x[1] = gsl_ran_gaussian(r, sig);
	x[2] = gsl_ran_gaussian(r, sig);

	double d = norm(x);
	addvec(pi, x, pf); // apply the position change
	delete[] x;

	return d;
}

//find the projection of the vector in direction of 3 rotating axes
// use this for gaussian correction
double System::find_project_dist_axes(int heindex0, double *newv, double *oldv , double *dis_vector_project )
{

	double *fvecx, *fvecy, *fvecz, *tempvec_dis , *tempvec;
	fvecx = new double[3];
	fvecy = new double[3];
	fvecz = new double[3];
	tempvec_dis = new double[3];
	tempvec = new double[3];

	subvec(oldv,newv,tempvec_dis);
	cout << "tempvec " <<  tempvec_dis[0] <<" "<< tempvec_dis[1] << " "<<tempvec_dis[2]<<endl;
	//direction of x hevec 
	multvec(he[heindex0].hevec, 1/norm(he[heindex0].hevec),fvecx);
	dis_vector_project[0]=dot(tempvec_dis,fvecx);

	//direction of y pi -hecent
	subvec(he[heindex0].hecent,oldv,tempvec);
	multvec(tempvec, 1/norm(tempvec),fvecy);
	dis_vector_project[1]=dot(tempvec_dis,fvecy);

	//derection of z cross(hevec, y)
	cross(he[heindex0].hevec, fvecy, tempvec); 
	multvec(tempvec, 1/norm(tempvec),fvecz);
	dis_vector_project[2]=dot(tempvec_dis,fvecy);

	double d= norm(tempvec_dis);
	delete[] fvecx;
	delete[] fvecy;
	delete[] fvecz;
	delete[] tempvec_dis;
	delete[] tempvec;
	

	return(d);
}


double System::move_p_rotate_axes(int heindex0,double len_v, double *pi, double *pf, gsl_rng *r, double *dis_vector)
{
	// this is incomplete XXX
	double *tempvec,*fvecx, *fvecy, *fvecz; // , *p;

	double *x;
	x = new double[3];

	x[0] = l_thermal_sigma* (gsl_rng_uniform(r)-.5);
	x[1] = l_thermal_sigma* (gsl_rng_uniform(r)-.5);

	//this is theta

	x[2] = theta_thermal_kappa* (gsl_rng_uniform(r)-.5);


	multvec(x,1,dis_vector);
	double d = norm(x);


	tempvec = new double[3];
	fvecx = new double[3];
	fvecy = new double[3];
	fvecz = new double[3];
		
	//direction of x hevec 
	multvec(he[heindex0].hevec, x[0]/norm(he[heindex0].hevec),fvecx);
	

	//direction of y pi -hecent
	subvec(he[heindex0].hecent,pi,tempvec);
	multvec(tempvec, x[1]/norm(tempvec),fvecy);

	//derection of z cross(hevec, y)
	cross(he[heindex0].hevec, fvecy, tempvec); 
	multvec(tempvec, x[2]/norm(tempvec),fvecz);

	// add to hecent

	tempvec[0]=fvecx[0]+fvecy[0];
	tempvec[1]=fvecx[1]+fvecy[1];
	tempvec[2]=fvecx[2]+fvecy[2];

	// apply the position change
	addvec(pi, tempvec, pf); 

	// now rotate it 

	//cout<< "in new_vertex newv is " <<newv[0] <<" "<<newv[1] <<" " <<newv[2] << endl;
	
	delete[] tempvec;
	delete[] fvecx;
	delete[] fvecy;
	delete[] fvecz;
	delete[] x;

	return d;

}



double System::move_p_gaussian_axes(int heindex0,double len_v, double *pi, double *pf, gsl_rng *r, double *dis_vector)
{

	double *tempvec,*fvecx, *fvecy, *fvecz; // , *p;

	double *x;
	x = new double[3];

	//double sig = gaussian_sigma;
	//cout << " sig is " <<sig<<endl;

	double sig = gaussian_sigma;
	x[0] = gsl_ran_gaussian(r, sig);
	x[1] = gsl_ran_gaussian(r, sig);

	x[2] = gsl_ran_gaussian(r, sig);


	 // we send this back for claculation of vp

	//for now keep it a box ! XXX

	/*x[0] = l_thermal_sigma* (gsl_rng_uniform(r)-.5);
	x[1] = l_thermal_sigma* (gsl_rng_uniform(r)-.5);
	x[2] = l_thermal_kappa* (gsl_rng_uniform(r)-.5);*/


	multvec(x,1,dis_vector);
	double d = norm(x);


	tempvec = new double[3];
	fvecx = new double[3];
	fvecy = new double[3];
	fvecz = new double[3];
		
	//direction of x hevec 
	multvec(he[heindex0].hevec, x[0]/norm(he[heindex0].hevec),fvecx);
	

	//direction of y pi -hecent
	subvec(he[heindex0].hecent,pi,tempvec);
	multvec(tempvec, x[1]/norm(tempvec),fvecy);

	//derection of z cross(hevec, y)
	cross(he[heindex0].hevec, fvecy, tempvec); 
	multvec(tempvec, x[2]/norm(tempvec),fvecz);

	// add to hecent

	tempvec[0]=fvecx[0]+fvecy[0]+fvecz[0];
	tempvec[1]=fvecx[1]+fvecy[1]+fvecz[1];
	tempvec[2]=fvecx[2]+fvecy[2]+fvecz[2];

	// apply the position change
	addvec(pi, tempvec, pf); 
	//cout<< "in new_vertex newv is " <<newv[0] <<" "<<newv[1] <<" " <<newv[2] << endl;
	
	delete[] tempvec;
	delete[] fvecx;
	delete[] fvecy;
	delete[] fvecz;
	delete[] x;

	return d;

}



double System::new_vertex_edge_and_move(int heindex0, double *newv, int etnew,gsl_rng *r)
{
	//cout << " in new_vertex_edge_and_move heindex0 is " << heindex0<<endl;
	double *tempvec, *fvec , *fvecx , *fvecy; 

	tempvec = new double[3];
	fvec = new double[3];
	fvecx = new double[3];
	fvecy = new double[3];


	double *x;
	x = new double[3];

	x[0] = 2.0 * l_thermal_sigma* (gsl_rng_uniform(r)-0.5);
	x[1] = 2.0 * l_thermal_sigma* (gsl_rng_uniform(r)-0.5);

	//cout << "gsl_rng_uniform(r)-0.5 " << gsl_rng_uniform(r)-0.5 <<endl;
	//cout << "l_thermal_sigma " << l_thermal_sigma << endl;
	

	//this is theta

	x[2] = 2.0 * theta_thermal_kappa* (gsl_rng_uniform(r)-0.5);

	//cout << "X " << x[0] << " " << x[1] << " " << x[2] <<endl;

	int heopindex0 = heidtoindex[he[heindex0].opid];
	//cout << "heopindex0 is  "<< heopindex0 <<endl;
	get_normal(he[heopindex0].id);
	int et = he[heindex0].type;
	
	
	//cout <<"heopindex0 " <<heopindex0 <<endl;
	// find the angle

	/*g.phi0[0] = 1.05;
    g.phi0[1] = 1.17;
    g.phi0[2] = .98;
    g.phi0[3] = 1.05;*/
	double angle=1.05;
	if (et==1 && etnew==2) angle=phi0[1]; // 1 -> 2 T3 and T4 (5fold vertex)
	else if (et==2 && etnew==0 ) angle=phi0[2]; // 2 -> 0 T3 and T4
	else if (et==0 && etnew==1 ) angle=phi0[2]; // 0 -> 1 T3 and T4
	else if (et==3 && etnew==1 ) angle=phi0[2]; // 3 -> 1 T3 
	else if (et==2 && etnew==3 ) angle=phi0[2]; // 2 -> 3 T3 

	// XXX should consider 0 -> 1 ? T3 ?
	// the rest are considered 60 degrees

	// hevec is x direction to find the vector 
	// - sign is because of considering this edge and next edge
	double ll=l0[et];

	multvec(he[heindex0].hevec,(ll*(1+x[0])*(-cos(angle)))/norm(he[heindex0].hevec),fvecx);
	//cout << " he[heindex0].hevec " << he[heindex0].hevec[0] <<" "<< he[heindex0].hevec[1] << he[heindex0].hevec[2] <<endl;
	//cout << "ll " << ll <<endl;
	//cout << "x[0] " << x[0] <<endl;
	//cout << " -cos(angle) " << -cos(angle) <<endl; 
	//cout << "ll*(1+x[0])*(-cos(angle)))/norm(he[heindex0].hevec) " << ll*(1+x[0])*(-cos(angle))/norm(he[heindex0].hevec) <<endl;
	//cout<< " fvecx" << fvecx[0] <<" " << fvecx[1] <<" " << fvecx[2] <<" " << endl;
	
	// tempvec is y direction to find the vector
	cross(he[heopindex0].n, he[heindex0].hevec, tempvec); 
	
	//cout<< " tempvec" << tempvec[0] <<" " << tempvec[1] <<" " << tempvec[2] <<" " << endl;
	//cout<< " he[heopindex0].n" << he[heopindex0].n[0] <<" " << he[heopindex0].n[1] <<" " << he[heopindex0].n[2] <<" " << endl;
	if (he[heopindex0].n[0]==0 && he[heopindex0].n[1]==0 && he[heopindex0].n[2]==0){
        std::cout << "error in new_vertex_edge_and_move" << std::endl;
        exit(-1);
    }
	multvec(tempvec,ll*sin(angle)*(1+x[1])/norm(tempvec),fvecy);
	//cout<< " fvecy" << fvecy[0] <<" " << fvecy[1] <<" " << fvecy[2] <<" " << endl;

	addvec(fvecx,fvecy,fvec);

	//cout << "len new edge is " << norm(fvec) <<endl;
	//exit(-1);
 
	// find the rotate angle

	/*gg.theta0[0] = atof(argv[5]);
    g.theta0[1] = atof(argv[6]);
    g.theta0[2] = g.theta0[0];   // CD-CD
    g.theta0[3] = g.theta0[0];  */


	double theta = theta0[0]; // .24 for all angles
	if (et==1 || et==2) theta=theta0[1];
	rotatevec(fvec, he[heopindex0].hevec, theta*(1+x[2]), tempvec); 
	
	addvec(v[vidtoindex[he[heindex0].vout]].co,tempvec,newv);

	
	//cout << "theta" << theta <<endl;

	delete[] tempvec;
	delete[] fvec;
	delete[] fvecx;
	delete[] fvecy;
	delete[] x;

	double d= sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]*.86*.86);
	return(d);
	
}


int System::new_vertex_edge(int heindex0, double *newv, int etnew)
{

	double *tempvec, *fvec , *fvecx , *fvecy;

	tempvec = new double[3];
	fvec = new double[3];
	fvecx = new double[3];
	fvecy = new double[3];

    //LBF 02/05/26: I think this is getting an invalid heopindex0, causing
    //the normal vector to be zero
    //OR he[heopindex0] is messed up by some previous move (fission?)
	int heopindex0 = heidtoindex[he[heindex0].opid]; //TODO: add a check on this index
	int normal_result = get_normal(he[heindex0].id);
    int normal_op_result = get_normal(he[heindex0].opid);
	int et = he[heindex0].type;

	// heopindex0's own normal is only defined when it's part of a complete
	// closed face (get_normal returns -1 and zeroes it out otherwise -- see
	// get_normal). That's common on a heavily eroded remnant, where the
	// edge adjacent to heindex0 may itself be boundary-facing with no real
	// triangle on either side nearby. Negating heindex0's own normal (the
	// face on the OPPOSITE side of this same edge) was tried first, but
	// measured badly wrong in practice (reconstructed position off by
	// ~1.8, against a placement sigma of ~0.1) -- heopindex0 sitting at a
	// sharp, concave fold (exactly where this comes up) means the two
	// sides are nowhere near antiparallel, so that assumption doesn't
	// hold here. Instead, walk a few steps along heopindex0's own
	// boundary-loop chain (nextid_boundary/previd_boundary) looking for a
	// nearby boundary edge whose OWN opposite is a genuine, complete
	// triangle -- i.e. an actual real face near this location rather than
	// an assumption about this one edge's geometry. For a shell whose
	// curvature doesn't change sharply over a few edge-lengths (true
	// almost everywhere except immediately at the fold itself), that
	// real, nearby face's normal is a much better local proxy.
	double opnormal_fallback[3];
	bool used_fallback_normal = false;
	if (normal_op_result == -1)
	{
		const int max_steps = 6;
		int walkindex = heopindex0;
		for (int dir = 0; dir < 2 && !used_fallback_normal; dir++)
		{
			walkindex = heopindex0;
			for (int step = 0; step < max_steps; step++)
			{
				int nextid_walk = (dir == 0) ? he[walkindex].nextid_boundary : he[walkindex].previd_boundary;
				if (nextid_walk == -1) break;
				walkindex = heidtoindex[nextid_walk];
				if (walkindex == heopindex0) break; // looped all the way around
				int candopindex = heidtoindex[he[walkindex].opid];
				if (get_normal(he[walkindex].opid) == 1)
				{
					opnormal_fallback[0] = he[candopindex].n[0];
					opnormal_fallback[1] = he[candopindex].n[1];
					opnormal_fallback[2] = he[candopindex].n[2];
					used_fallback_normal = true;
					break;
				}
			}
		}
	}

	//cout <<"heopindex0 " <<heopindex0 <<endl;
	// find the angle

	/*g.phi0[0] = 1.05;
    g.phi0[1] = 1.17;
    g.phi0[2] = .98;
    g.phi0[3] = 1.05;*/
	double angle=1.05;
	if (et==1 && etnew==2) angle=phi0[1]; // 1 -> 2 T3 and T4 (5fold vertex)
	else if (et==2 && etnew==0 ) angle=phi0[2]; // 2 -> 0 T3 and T4
	else if (et==0 && etnew==1 ) angle=phi0[2]; // 0 -> 1 T3 and T4
	else if (et==3 && etnew==1 ) angle=phi0[2]; // 3 -> 1 T3 
	else if (et==2 && etnew==3 ) angle=phi0[2]; // 2 -> 3 T3 

	// XXX should consider 0 -> 1 ? T3 ?
	// the rest are considered 60 degrees

	// hevec is x direction to find the vector 
	// - sign is because of considering this edge and next edge

	multvec(he[heindex0].hevec,-cos(angle)*l0[et]/norm(he[heindex0].hevec),fvecx);
	//cout<< " fvecy" << fvecx[0] <<" " << fvecx[1] <<" " << fvecx[2] <<" " << endl;
	
	// tempvec is y direction to find the vector
	if (used_fallback_normal)
	{
		cross(opnormal_fallback, he[heindex0].hevec, tempvec);
	}
	else
	{
		cross(he[heopindex0].n, he[heindex0].hevec, tempvec);
	}

	//cout<< " tempvec" << tempvec[0] <<" " << tempvec[1] <<" " << tempvec[2] <<" " << endl;
	//cout<< " he[heopindex0].n" << he[heopindex0].n[0] <<" " << he[heopindex0].n[1] <<" " << he[heopindex0].n[2] <<" " << endl;
	//LBF 3/6/26: modifying this to just reject move, not exit simulation
	if (!used_fallback_normal && he[heopindex0].n[0]==0 && he[heopindex0].n[1]==0 && he[heopindex0].n[2]==0){
        std::cout << "error in new vertex edge" << std::endl;
        std::cout << "heopindex0: " << heopindex0 << std::endl;
        std::cout << "heindex0: " << heindex0 << std::endl;
        std::cout << "opid: " << he[heindex0].opid << std::endl;
        std::cout << "normal result: " << normal_result << std::endl;
        std::cout << "normal op result: " << normal_op_result << std::endl;
        return -1;
        //exit(-1);
    }
	multvec(tempvec,sin(angle)*l0[et]/norm(tempvec),fvecy);
	//cout<< " fvecy" << fvecy[0] <<" " << fvecy[1] <<" " << fvecy[2] <<" " << endl;

	addvec(fvecx,fvecy,fvec);

	// find the rotate angle

	/*gg.theta0[0] = atof(argv[5]);
    g.theta0[1] = atof(argv[6]);
    g.theta0[2] = g.theta0[0];   // CD-CD
    g.theta0[3] = g.theta0[0];  */


	double theta = theta0[0]; // .24 for all angles
	if (et==1 || et==2) theta=theta0[1];
	rotatevec(fvec, he[heopindex0].hevec, theta, tempvec); 
	
	addvec(v[vidtoindex[he[heindex0].vout]].co,tempvec,newv);

	

	delete[] tempvec;
	delete[] fvec;
	delete[] fvecx;
	delete[] fvecy;

    return 1;
	
}

void System::new_vertex(int heindex0, double *newv)
{

	double *tempvec, *fvec; // , *p;

	tempvec = new double[3];
	fvec = new double[3];
	//p = new double[3];
	//hecenter(heindex0,vcenter); // find edge center
	int heopindex0 = heidtoindex[he[heindex0].opid];
	//cout << "hecenter is " << he[heindex0].hecent[0] <<" " <<he[heindex0].hecent[1] <<" " <<he[heindex0].hecent[2] <<" " <<endl;

	cross(he[heopindex0].n, he[heindex0].hevec, tempvec); //direction to find the vector
	//cout<< "cross tempvec is "<<tempvec[0] << " " <<  tempvec[1] << " " << tempvec[2] << " " <<endl;
	//cout<< "norm tempvec is" << norm(tempvec)<<endl;
	//cout<< "hevec is " << he[heindex0].hevec[0] <<" " << he[heindex0].hevec[1] <<" "<< he[heindex0].hevec[2] <<endl;
	//cout<< " normal of opedge is " << he[heopindex0].n[0] <<" "<<he[heopindex0].n[1] <<" "<<he[heopindex0].n[2] <<endl;

	multvec(tempvec, 1 * .86 / norm(tempvec), fvec); // length correposonding to one triangle
	//cout<< "fvec is" << fvec[0] <<" " << fvec[1] << " " <<fvec[2] <<endl;
	//cout<< "norm (fvec) is " << norm(fvec)<<endl;

	//multvec(fvec,1,tempvec);

	rotatevec(fvec, he[heopindex0].hevec, (theta0[1] + theta0[0]) / 2, tempvec); // add this later
	//cout<< "new tempvec is "<<tempvec[0] << " " <<  tempvec[1] << " " << tempvec[2] << " " <<endl;
	/*double vx,vy,vz,ex,ey,ez,nm;//,vxr,vyr,vzr;
	vx=fvec[0];
	vy=fvec[1];
	vz=fvec[2];
	//finding normalized vector
	ex = he[heopindex0].hevec[0];
	ey = he[heopindex0].hevec[1];
	ez = he[heopindex0].hevec[2];

	//cout << "hevec is" << he[heindex0].hevec[0] << " " << he[heindex0].hevec[1] << " " << he[heindex0].hevec[2] <<endl;
	nm = norm(he[heopindex0].hevec);
	ex /= nm;
	ey /= nm;
	ez /= nm;
	double ct = cos((theta0[0]+theta0[0])/2);
	double st = sin((theta0[0]+theta0[0])/2);
	double mct = 1-cos((theta0[0]+theta0[0])/2);
	//rotating
	tempvec[0] = vx*(ct+ex*ex*mct) + vy*(ex*ey*mct-ez*st) + vz*(ex*ez*mct+ey*st);
	tempvec[1] = vx*(ey*ex*mct+ez*st) + vy*(ct+ey*ey*mct) + vz*(ey*ez*mct-ex*st);
	tempvec[2] = vx*(ez*ex*mct-ey*st) + vy*(ez*ey*mct+ex*st) + vz*(ct+ez*ez*mct);*/

	//find p
	//cout << "in new_vertex 444 temvec is " <<tempvec[0] <<" "<<tempvec[1] <<" " <<tempvec[2] << endl;
	//cout << "in new_vertex 444bbb hecent is " <<he[heindex0].hecent[0] <<" "<<he[heindex0].hecent[1] <<" " <<he[heindex0].hecent[2] << endl;

	newv[0] = he[heindex0].hecent[0] + tempvec[0];
	newv[1] = he[heindex0].hecent[1] + tempvec[1];
	newv[2] = he[heindex0].hecent[2] + tempvec[2];
	//addvec(he[heindex0].hecent,tempvec,newv);
	//cout<< "in new_vertex newv is " <<newv[0] <<" "<<newv[1] <<" " <<newv[2] << endl;
	delete[] tempvec;
	delete[] fvec;
	//delete[] p;
}


void System::new_vertex_points(int heindex0, int ind ,double *newv)
{

	double *tempvec,*fvecx, *fvecy, *fvecz; // , *p;

	tempvec = new double[3];
	fvecx = new double[3];
	fvecy = new double[3];
	fvecz = new double[3];
	
	int heopindex0 = heidtoindex[he[heindex0].opid];
	
	//direction of x hevec 
	multvec(he[heindex0].hevec, dist_points[ind][0],fvecx);
	

	//direction of y tempvec

	cross(he[heopindex0].n, he[heindex0].hevec, tempvec); 
	multvec(tempvec, dist_points[ind][1],fvecy);

	//derection of z n
	multvec(he[heindex0].n, dist_points[ind][2],fvecz);

	// add to hecent

	tempvec[0]=fvecx[0]+fvecy[0]+fvecz[0];
	tempvec[1]=fvecx[1]+fvecy[1]+fvecz[1];
	tempvec[2]=fvecx[2]+fvecy[2]+fvecz[2];

	addvec( tempvec , he[heopindex0].hecent, newv); 

	
	cout<< "in new_vertex newv is " <<newv[0] <<" "<<newv[1] <<" " <<newv[2] << endl;
	delete[] tempvec;
	delete[] fvecx;
	delete[] fvecy;
	delete[] fvecz;

}


void System::hecenter(int heindex, double *vcenter)
{
	//cout << "he[heindex].vin" << he[heindex].vin;
	int vindexi = vidtoindex[he[heindex].vin];
	//cout << " he[heindex].vout " << he[heindex].vout;
	int vindexj = vidtoindex[he[heindex].vout];
	double *tempvec;
	tempvec = new double[3];
	//cout << "in he center" <<endl;
	addvec(v[vindexi].co, v[vindexj].co, tempvec);
	multvec(tempvec, .5, vcenter);

	delete[] tempvec;

	//cout << "in hecenter hei " << vi[0] << endl;
}
void System::helen(int heindex, double *helen)
{
	int vindexi = vidtoindex[he[heindex].vin];
	//cout << " he[heindex].vout " << he[heindex].vout;
	int vindexj = vidtoindex[he[heindex].vout];
	double *tempvec;
	tempvec = new double[3];
	//cout << "in he center" <<endl;
	subvec(v[vindexi].co, v[vindexj].co, tempvec);

	*helen = norm(tempvec);
	//cout << " in helen " << *helen<< endl;
	delete[] tempvec;
}

int System::get_normal(int heid0)
{
	int heindex0 = heidtoindex[heid0];
	//cout << "in get_normal" <<endl;
	update_half_edge(heid0);
	//int etype=he[heindex0].type;
	if (he[heindex0].nextid == -1 || he[heindex0].previd == -1)
	{
		he[heindex0].n[0] = 0;
		he[heindex0].n[1] = 0;
		he[heindex0].n[2] = 0;
		//cout << " on boundary no normal! " <<endl;
		return (-1);
	}

	double *vec2 = new double[3];
	if (he[heindex0].nextid != -1)
	{
		update_half_edge(he[heindex0].nextid);
		int nextindex0 = heidtoindex[he[heindex0].nextid];
		cross(he[heindex0].hevec, he[nextindex0].hevec, vec2);
	}
	else
	{
		update_half_edge(he[heindex0].previd);
		int previndex0 = heidtoindex[he[heindex0].previd];
		cross(he[previndex0].hevec, he[heindex0].hevec, vec2);
	}
	double nm = norm(vec2);

	he[heindex0].n[0] = vec2[0] / nm;
	he[heindex0].n[1] = vec2[1] / nm;
	he[heindex0].n[2] = vec2[2] / nm;

	//cout<< "normal is"  << "he[heindex0].n[0] "<< he[heindex0].n[0] << " he[heindex0].n[1] "<<he[heindex0].n[1] << "he[heindex0].n[2] " <<he[heindex0].n[2] <<endl;
	//cout <<endl;
	//delete[] vec;
	delete[] vec2; //delete[] nNext;
	return 1;
}

void System::update_excluder_top_he(int heid)
{
	double *vtemp = new double[3];
	double *vtemp2 = new double[3];

	int heindex0 = heidtoindex[heid];
	int heindexop = heidtoindex[he[heindex0].opid];

	if (is_boundary(heid) > 0)
	{
		multvec(he[heindexop].n, .425, vtemp);
		addvec(he[heindex0].hecent, vtemp, he[heindex0].hetop);
	}
	else if (is_boundary(he[heindex0].opid) > 0)
	{
		multvec(he[heindex0].n, .425, vtemp);
		addvec(he[heindex0].hecent, vtemp, he[heindex0].hetop);
	}
	else
	{
		addvec(he[heindex0].n, he[heindexop].n, vtemp2); //averaging the two normals
		multvec(vtemp2, .2125, vtemp);
		addvec(he[heindex0].hecent, vtemp, he[heindex0].hetop);
	}

	delete[] vtemp;
	delete[] vtemp2;
}

void System::update_excluder_top()
{

	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		update_excluder_top_he(it->id);
	}
}

void System::update_normals()
{
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		//if (it->nextid!=-1 && it->previd!=-1) {
		get_normal(it->id); //}
							//cout << "update normal of edge" << it->id << it->n[0] << " "<< it->n[1] << " " <<it->n[2] <<endl;
	}

	//for (vector<HE>::iterator it = he.begin() ; it != he.end(); ++it) {
	//if (it->nextid!=-1 && it->previd!=-1) {
	//get_normal(it->id); //}
	//cout << "After update normal of edge" << it->id << it->n[0] << " "<< it->n[1] << " " <<it->n[2] <<endl;
	//cout << "normal of op edge" << it->opid << he[heidtoindex[it->opid)].n[0] << " " << he[heidtoindex[it->opid)].n[1] <<" " << he[heidtoindex[it->opid)].n[2]<<endl;
	//}
}

void System::update_normals_vertex(int vindex0)
{
	for (vector<int>::iterator ithe = v[vindex0].hein.begin(); ithe != v[vindex0].hein.end(); ithe++)
	{
		get_normal(*ithe);
		int heindex = heidtoindex[*ithe];
		get_normal(he[heindex].opid);
		if (he[heindex].previd != -1)
		{
			get_normal(he[heindex].previd);
			get_normal(he[heidtoindex[he[heindex].previd]].opid);
		}
		if (he[heindex].nextid != -1)
		{
			get_normal(he[heindex].nextid);
			get_normal(he[heidtoindex[he[heindex].nextid]].opid);
		}

		if (is_boundary(he[heindex].opid) > 0)
		{
			int opindex = heidtoindex[he[heindex].opid];
			if (he[opindex].previd != -1)
			{
				get_normal(he[opindex].previd);
				get_normal(he[heidtoindex[he[opindex].previd]].opid);
			}
			if (he[opindex].nextid != -1)
			{
				get_normal(he[opindex].nextid);
				get_normal(he[heidtoindex[he[opindex].nextid]].opid);
			}
		}
	}
}

void System::update_geometry_vertex(int vindex0)
{
	//cout << "in update System vertex vindex0 " <<vindex0 <<endl;
	for (vector<int>::iterator ithe = v[vindex0].hein.begin(); ithe != v[vindex0].hein.end(); ithe++)
	{

		int heindex = heidtoindex[*ithe];

		update_half_edge(*ithe);
		update_half_edge(he[heindex].opid);
		if (he[heindex].previd != -1)
		{
			update_half_edge(he[heindex].previd);
			update_half_edge(he[heidtoindex[he[heindex].previd]].opid);
		}

		if (he[heindex].nextid != -1)
		{
			update_half_edge(he[heindex].nextid);
			update_half_edge(he[heidtoindex[he[heindex].nextid]].opid);
		}

		if (is_boundary(he[heindex].opid) > 0)
		{
			int opindex = heidtoindex[he[heindex].opid];
			if (he[opindex].previd != -1)
			{
				update_half_edge(he[opindex].previd);
				update_half_edge(he[heidtoindex[he[opindex].previd]].opid);
			}
			if (he[opindex].nextid != -1)
			{
				update_half_edge(he[opindex].nextid);
				update_half_edge(he[heidtoindex[he[opindex].nextid]].opid);
			}
		}
	}
}

void System::update_excluder_top_vertex(int vindex0)
{

	for (vector<int>::iterator ithe = v[vindex0].hein.begin(); ithe != v[vindex0].hein.end(); ithe++)
	{
		update_excluder_top_he(*ithe);
	}
}

int System::check_inside_overlap(int heid0)
{
	int heindex0 = heidtoindex[heid0];
	int opindex = heidtoindex[he[heindex0].opid];
	// No face behind this boundary edge: the dimer has a hole on both sides
	// (attempt_remove_merge_dimer can leave such dimers). The addition moves
	// place the new subunit relative to that face, so nothing can be added here.
	if (he[opindex].nextid == -1)
		return -1;
	if (Nhe <= 180)
		return 1;
	int vi1 = he[opindex].vin;
	int vi2 = he[opindex].vout;
	int nextopid = he[opindex].nextid;
	int vi3 = he[heidtoindex[nextopid]].vout;
	if ((vi3 == vi1) || (vi3 == vi2))
	{
		cout << " wrong in inside !" << endl;
		exit(-1);
	}
	double xyz0[3];

	double XCM = 0;
	double YCM = 0;
	double ZCM = 0;
	// find CM
	/*for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
	{    
		XCM +=it->co[0];
		YCM +=it->co[1];
		ZCM +=it->co[2];

	}*/

	xyz0[0] = XCM / Nv;
	xyz0[1] = YCM / Nv;
	xyz0[2] = ZCM / Nv;
	//int nooverlap=0;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); it++)
	{

		if ((it->id != heid0) && (it->opid != heid0))
		{
			//cout << "checkoverlap "<< it->id << " and " << heid0 <<endl;
			int vj1 = it->vin;
			int vj2 = it->vout;

			if (vi1 != vj1 && vi1 != vj2 && vi2 != vj1 && vi2 != vj2 && vi3 != vj1 && vi3 != vj2)
			{

				if (tri_tri_overlap_test_3d(v[vidtoindex[vi1]].co, v[vidtoindex[vi2]].co, v[vidtoindex[vi3]].co,
											v[vidtoindex[vj1]].co, v[vidtoindex[vj2]].co, xyz0) > 0)
				{
					return -1;
				}

				// double check ovelap ?? TEMP 1022

				int tempnextid = it->nextid;
				if (tempnextid == -1)
				{
					tempnextid = he[heidtoindex[it->opid]].nextid;
				}
				if (tempnextid == -1)
					continue; // dimer with a hole on both sides: no face to test, its edge was tested above
				if (tri_tri_overlap_test_3d(v[vidtoindex[vi1]].co, v[vidtoindex[vi2]].co, v[vidtoindex[vi3]].co,
											it->hecent, he[heidtoindex[tempnextid]].hecent, xyz0) > 0)
				{
					return -1;
				}
				//else
				//{
				//	nooverlap++;
				//}
			}
			//else{
			//	cout << "vi1 " << vi1 <<" vi2 " << vi2  <<" vi3 " << vi3 << " vj1 " << vj1<< " vj2 " << vj2<< endl;
			//}
		}
	}

	//cout << "nooverlapInsideTest " << nooverlap << " - Nhe " << Nhe << " -- " <<endl;
	return 1;
}

int System::do_intersect(int heid1, int heid2)
{
	if (is_boundary(heid1) > 0 || is_boundary(heid2) > 0)
	{
		return 0;
	}
	//int n_vertices_shared=shared_vertices( heid1,  heid2);
	//if (n_vertices_shared==0){
	int vi1 = he[heidtoindex[heid1]].vin;
	int vi2 = he[heidtoindex[heid1]].vout;
	int nextid1 = he[heidtoindex[heid1]].nextid;
	int vi3 = he[heidtoindex[nextid1]].vout;
	int vj1 = he[heidtoindex[heid2]].vin;
	int vj2 = he[heidtoindex[heid2]].vout;
	int nextid2 = he[heidtoindex[heid2]].nextid;
	int vj3 = he[heidtoindex[nextid2]].vout;

	if (vi1 == vj1 || vi1 == vj2 || vi1 == vj3)
	{
		return 0;
	}
	if (vi2 == vj1 || vi2 == vj2 || vi2 == vj3)
	{
		return 0;
	}
	if (vi3 == vj1 || vi3 == vj2 || vi3 == vj3)
	{
		return 0;
	}

	int overlap = 0;

	overlap = tri_tri_overlap_test_3d(v[vidtoindex[vi1]].co, v[vidtoindex[vi2]].co, v[vidtoindex[vi3]].co,
									  v[vidtoindex[vj1]].co, v[vidtoindex[vj2]].co, v[vidtoindex[vj3]].co);

	if (overlap == 1)
		return overlap;

	/* check intersect with top triangle */

	overlap = tri_tri_overlap_test_3d(v[vidtoindex[vi1]].co, v[vidtoindex[vi2]].co, he[heidtoindex[heid1]].hetop,
									  v[vidtoindex[vj1]].co, v[vidtoindex[vj2]].co, he[heidtoindex[heid2]].hetop);

	if (overlap == 1)
		return overlap;

	overlap = tri_tri_overlap_test_3d(v[vidtoindex[vi1]].co, v[vidtoindex[vi2]].co, v[vidtoindex[vi3]].co,
									  v[vidtoindex[vj1]].co, v[vidtoindex[vj2]].co, he[heidtoindex[heid2]].hetop);

	if (overlap == 1)
		return overlap;

	overlap = tri_tri_overlap_test_3d(v[vidtoindex[vi1]].co, v[vidtoindex[vi2]].co, he[heidtoindex[heid1]].hetop,
									  v[vidtoindex[vj1]].co, v[vidtoindex[vj2]].co, v[vidtoindex[vj3]].co);

	return overlap;
}

int System::find_overlap_all()
{
	for (vector<VTX>::iterator it = v.begin(); it != v.end(); it++)
	{
		check_overlap_g(it->vid);
	}
	return 0;
}

int System::find_overlap_g(int vid0)
{
	if (Nhe < 22)
	{
		return 1;
	}
	//cout << "in _find_overlap_g" <<endl;
	int vindex0 = vidtoindex[vid0];
	double mindis = .2;
	for (vector<int>::iterator itv = v[vindex0].vneigh.begin(); itv != v[vindex0].vneigh.end(); itv++)
	{

		int vindex1 = vidtoindex[*itv]; //neighbor v
		if (vindex1 != -1)
		{
			//if (veclen(v[vindex0].co,v[vindex1].co )<.1) { return -1;} // check vertex vertx overlap

			//if (is_vboundary(*itv)>0 && is_vboundary(vid0)>0 ) {mindis=.1; }
			//else { mindis=.2;}
			if (veclen(v[vindex1].co, v[vindex0].co) < l0[0] * mindis)
			{
				cout << "In find_overlap overlap vindex0 vindex1 " << vindex0 << " " << vindex1 << endl;
				exit(-1);
			}

			for (vector<int>::iterator itneigh = v[vindex1].hein.begin(); itneigh != v[vindex1].hein.end(); itneigh++) //neigbor vertex hein s
			{
				int heid1 = *itneigh;

				if (is_boundary(heid1) > 0)
				{
					heid1 = he[heidtoindex[heid1]].opid;
				}
				int heindex1 = heidtoindex[heid1];
				for (vector<int>::iterator it = v[vindex0].hein.begin(); it != v[vindex0].hein.end(); it++) //this vertex hein s
				{
					int heid0 = *it;
					int cH = connectedH(heid0, heid1);
					int cvin = connected(vid0, he[heid0].vin);
					int cvout = connected(vid0, he[heid0].vout);
					if (cH == 0 && cvin == 0 && cvout == 0 && heid0 != he[heindex1].id && heid0 != he[heindex1].opid)
					{
						if (is_boundary(heid1) > 0)
						{
							heid0 = he[heidtoindex[heid1]].opid;
						}
						int heindex0 = heidtoindex[heid0];
						if (veclen(v[vindex0].co, he[heindex1].hecent) < l0[0] * .2)
						{
							cout << "In find_overlap overlap heindex1 vindex0 " << heindex1 << " " << vindex0 << endl;
							exit(-1);
						}
						if (veclen(v[vindex1].co, he[heindex0].hecent) < l0[0] * .2)
						{
							cout << "In find_overlap overlap heindex0 vindex1 " << heindex0 << " " << vindex1 << endl;
							exit(-1);
						}

						if (veclen(he[heindex0].hecent, he[heindex1].hecent) < l0[0] * .2)
						{
							cout << "In find_overlap overlap heindex0 heindex1 " << heindex0 << " " << heindex1 << endl;
							exit(-1);
						}
						if (do_intersect(heid0, heid1) > 0)
						{
							cout << "In find_overlap overlap triangles of  " << heindex0 << " " << heindex1 << endl;
							exit(-1);
						}
					}
				}
			}
		}
	}
	return 1;
}

/* True if the two halfedges, or the triangles do_intersect builds on them
 * (their next's far vertex), touch a pair of split partners (see
 * update_split_partners): elements that met at the vertex before it was split
 * still meet at the same point, so check_overlap_g does not test them
 * against each other until the pair has separated. */
bool System::split_joined(int heindex0, int heindex1)
{
	auto corners = [&](int heindex, int *c) {
		c[0] = he[heindex].vin;
		c[1] = he[heindex].vout;
		c[2] = (he[heindex].nextid != -1) ? he[heidtoindex[he[heindex].nextid]].vout : -1;
	};
	int c0[3], c1[3];
	corners(heindex0, c0);
	corners(heindex1, c1);
	for (int p : c0)
	{
		if (p == -1)
			continue;
		long long int q = v[vidtoindex[p]].split_partner;
		if (q == -1)
			continue;
		for (int r : c1)
			if (r != -1 && q == r)
				return true;
	}
	return false;
}

/* A vertex split (MC::attempt_split_vertex) leaves the two new vertices at
 * the same position, so the pair is exempt from check_overlap_g until normal
 * vertex moves have separated them. Called once per sweep, on an accepted
 * configuration: a pair stops being exempt as soon as both vertices pass the
 * full overlap check without the exemption. */
void System::update_split_partners()
{
	for (int i = 0; i < Nv; i++)
	{
		long long int p = v[i].split_partner;
		if (p == -1)
			continue;
		if (p < 0 || p >= Nvlast || vidtoindex[p] == -1)
		{
			v[i].split_partner = -1;
			continue;
		}
		int pindex = vidtoindex[p];
		if (v[pindex].split_partner != v[i].vid)
		{
			v[i].split_partner = -1;
			continue;
		}
		v[i].split_partner = -1;
		v[pindex].split_partner = -1;
		if (check_overlap_g(v[i].vid) < 0 || check_overlap_g(p) < 0)
		{
			v[i].split_partner = p;
			v[pindex].split_partner = v[i].vid;
		}
	}
}

int System::check_overlap_g(int vid0)
{
	if (Nhe < 22)
	{
		return 1;
	}
	//cout << "in _check_overlap_g" <<endl;
	int vindex0 = vidtoindex[vid0];
	double mindis = .2;

	//check overlap with neighbors
	for (vector<int>::iterator itv = v[vindex0].vneigh.begin(); itv != v[vindex0].vneigh.end(); itv++)
	{
		//cout<< " "
		int vindex1 = vidtoindex[*itv]; //neighbor v
		
		if (vindex1==-1) {
			
			cout << "in checkoverlap wrong neigh updating neigh!"<<endl;
			//exit(-1);
			//update_index();

			update_neigh_vertex(vid0);
			update_neigh_vertex_and_neigh(vid0);
			//update_index();
			//update_neigh();
			break;
			//update_neigh_vertex_and_neigh(*itv);
		}
	}
	for (vector<int>::iterator itv = v[vindex0].vneigh.begin(); itv != v[vindex0].vneigh.end(); itv++)
	{
		//cout<< " "
		int vindex1 = vidtoindex[*itv]; //neighbor v
		
		if (vindex1==-1) {
			
			cout << "in checkoverlap wrong neigh !"<<endl;
			exit(-1);
			
		}
		else if (v[vindex0].split_partner == v[vindex1].vid)
		{
			continue; // just split apart: exempt until update_split_partners clears it
		}
		else
		{
			//if (veclen(v[vindex0].co,v[vindex1].co )<.1) { return -1;} // check vertex vertx overlap

			//if (is_vboundary(*itv)>0 && is_vboundary(vid0)>0 ) {mindis=.1; }
			//else { mindis=.2;}
			if (veclen(v[vindex1].co, v[vindex0].co) < l0[0] * mindis) // vertex vertex overlap
			{
				return -1;
			}

			for (vector<int>::iterator itneigh = v[vindex1].hein.begin(); itneigh != v[vindex1].hein.end(); itneigh++) //neigbor vertex hein s
			{
				int heid1 = *itneigh;

				//if (is_boundary(heid1)>0){ heid1=he[heidtoindex[heid1]].opid;} //why?
				int heindex1 = heidtoindex[heid1];
				/* 10/29 add spike ecluded volume */
				for (vector<int>::iterator it = v[vindex0].hein.begin(); it != v[vindex0].hein.end(); it++) //this vertex hein s
				{
					int heid0 = *it;
					if (heid0 != he[heindex1].id && heid0 != he[heindex1].opid && !split_joined(heidtoindex[heid0], heindex1))
					{
						//if (is_boundary(heid0)>0){ heid0=he[heidtoindex[heid1]].opid;} //why?
						int heindex0 = heidtoindex[heid0];

						if (veclen(v[vindex0].co, he[heindex1].hetop) < l0[0] * .2) 
						{
							return -1;
						} // hecent -vertex overlap
						if (veclen(v[vindex1].co, he[heindex0].hetop) < l0[0] * .2)
						{
							return -1;
						} // hecent -vertex overlap

						if (veclen(v[vindex0].co, he[heindex1].hecent) < l0[0] * .2)
						{
							return -1;
						} // hecent -vertex overlap
						if (veclen(v[vindex1].co, he[heindex0].hecent) < l0[0] * .2)
						{
							return -1;
						} // hecent -vertex overlap
						float mindishe = .2;
						//if (((is_boundary(heid1)>0) || (is_boundary(he[heidtoindex[heid1]].opid)>0) ) && ((is_boundary(heid0)>0) || (is_boundary(he[heidtoindex[heid0]].opid)>0))  && connectedH(heid1,heid0)>0){ mindishe=.25;}
						if (veclen(he[heindex0].hecent, he[heindex1].hecent) < l0[0] * mindishe)
						{
							return -1;
						} // hecent - hecent overlap
						if (veclen(he[heindex0].hetop, he[heindex1].hecent) < l0[0] * .2)
						{
							return -1;
						} // hetop - hecent overlap
						if (veclen(he[heindex0].hecent, he[heindex1].hetop) < l0[0] * .2)
						{
							return -1;
						} // hecent - hetop overlap

						if (do_intersect(heid0, heid1) > 0)
							return -1;
						
					}
				}
			}
		}
		
	}
	return 1;
}

int System::check_overlap_centerv(double *newv) /* checks this v point with all other hecenters and vertices*/
{
	if (Nhe <= 6)
		return 1;

	for (vector<HE>::iterator it = he.begin(); it != he.end(); it++)
	{
		double mindisvh = .2;
		if (veclen(it->hecent, newv) < l0[0] * mindisvh)
		{
			return -1;
		}
		if (veclen(it->hetop, newv) < l0[0] * mindisvh)
		{
			return -1;
		}
	}
	for (vector<VTX>::iterator it = v.begin(); it != v.end(); it++)
	{
		double mindis = .2;
		if (veclen(it->co, newv) < l0[0] * mindis)
		{
			return -1;
		}
	}

	return 1;
}

int System::check_overlap_centerh(double *newcenter) /* checks this he center point with all other hecenters*/
{
	if (Nhe <= 6)
		return 1;

	for (vector<HE>::iterator it = he.begin(); it != he.end(); it++)
	{
		double mindis = .25;
		//if (is_boundary(it->id)>0) mindis=.25;
		if (veclen(it->hecent, newcenter) < l0[0] * mindis)
		{
			return -1;
		}
		if (veclen(it->hetop, newcenter) < l0[0] * .2)
		{
			return -1;
		}
		double mindisvh = .2;
		if (veclen(v[vidtoindex[it->vin]].co, newcenter) < l0[0] * mindisvh)
		{
			return -1;
		}
	}

	return 1;
}

/*ENERGY HELPER FUNCTIONS */

double System::find_gbb(int etypenew, int etypenextofnew, int etypeprevifnew)
{
	double e1 = find_dg(etypenew, etypenextofnew, 0);
	double e2 = find_dg(etypenextofnew, etypeprevifnew, 0);
	double e3 = find_dg(etypeprevifnew, etypenew, 0);
	//cout << "e1 is " << e1 << " e2 is " << e2 << " e3 is " <<e3 <<endl;
	return e1 + e2 + e3;
}

double System::find_dg(int type, int typenext, bool drug)
{

	/*/if ((typenext == 1 || typenext == 2) and (drug != 0))
	{
		cout << "why drug on 1 2 " << endl;
		exit(-1);
	}*/


	/*if ((typenext == 1 || typenext == 2) and (drug != 0))
        {
                cout << "why drug on 1 2 " << endl;
                exit(-1);
        }*/

/*        double bindg = gb[type][typenext];

        if (((typenext == 0) || (typenext == 3)) && ((type == 0) || (type == 3))) {
        bindg +=  2*mudrug * drug;
        }
        else if (((typenext == 0) || (typenext == 3)) && ((type == 1) || (type == 2))) {
        bindg += mudrug * drug;
        }*/



	//std::cout << "type: " << type << " typenext: " << typenext << std::endl;
	//std::cout << "drug energy: " << gdrug[type][typenext] << std::endl;
	double bindg = gb[type][typenext] + drug * (gdrug[type][typenext]-mudrug);
	/*if (((typenext == 0) || (typenext == 3)) && ((type == 0) || (type == 3))) {
		bindg +=  2*(gdrug-mudrug) * drug;
	}
	else if (((typenext == 0) || (typenext == 3)) && ((type == 1) || (type == 2))) {
		bindg += (gdrug-mudrug) * drug;
	}
	else {
		bindg += (-mudrug) * drug;	
	}*/
	/*if ((type==0 || type==3) &&(typenext==0 || typenext==3)) {
		bindg+= (gdrug-mudrug)*drug;
	}
	else if ((type==2) && (typenext==0 || typenext==3)) {
		bindg+=(gdrug-mudrug)*drug;
	}*/

	/*if (type==3 && typenext==3 ) { //DC-DC //weak GB
		return drug*(gdrug-mudrug)+gb[3][3];
	} 
	else if (type==1 && typenext==2) { //BA-AB  // GB+dg //nodrug
		return gb+dg*gb[1][2];
	}	 
	else if ((type==0 && typenext==1)  )  { //T4 CD-BA  D->B   // GB+dg //nodrug
		return gb +dg*01;
	}  
	else if (type==2 && typenext==0) { //T4  AB-CD   B->C  //weak GB
		return drug*(gdrug-mudrug)+ gb ;
	}

	else if (  (type==3 && typenext==1))  { // T3  DC-BA   C->B  // GB+dg //nodrug
		
		return gb;
	}
	else if ((type==2 && typenext==3) ) { 	// T3 AB-(CC) DC  B->C(D) //weak GB 
		return drug*(gdrug-mudrug)+gb ;
	}*/

	//else if ( (type==0 && typenext==0)){//} || (type==0 && typenext==3) || (type==3 && typenext==0)) { //hexagonal sheet //DC-DC
	//	return 2*drug*(gdrug-mudrug)+ gb-5*dg*gb;
	//}
	//else if ((type=0 || type==0 )){
	//return drug*(gdrug-mudrug)+ gb-2*dg*gb;
	//}
	//} && (typenext==0 || typenext==3) ){  //very weak but dug binds both
	//cout << " should not exist " << "type " << type << "nexttype " << typenext<<endl;
	//exit(-1);
	//return 2*drug*(gdrug-mudrug);//gb-5*dg*gb;
	//return drug*(gdrug-mudrug)+ gb-1*dg*gb;
	//}
	//else if ((typenext==0 || typenext==3) ){
	//cout << " should not exist " << "type " << type << "nexttype " << typenext<<endl;
	//exit(-1);
	//return drug*(gdrug-mudrug);//gb-5*dg*gb;
	//}
	//else {
	//	return 0;
	//}
	return (bindg);
}

double System::stretch_energy(int heindex0)
{
	int et = he[heindex0].type;
	double leq = he[heindex0].holo ? l0h[et] : l0[et];

	//cout<<  "epsilon[et]" << epsilon[et]  <<endl;
	//cout<<  "(he[heindex0].l " << he[heindex0].l <<endl ;
	//cout <<"stretch energy is " <<  0.5 * epsilon[et] * (he[heindex0].l - leq) * (he[heindex0].l - leq) <<endl;
	return 0.5 * epsilon[et] * (he[heindex0].l - leq) * (he[heindex0].l - leq);
}

int System::check_bind_wedge(int heid0)
{
	int heindex0 = heidtoindex[heid0];
	get_normal(he[heindex0].id);
	get_normal(he[heindex0].opid);
	int opindex0 = heidtoindex[he[heindex0].opid];
	int nextindex0 = heidtoindex[he[heindex0].nextid];
	//int previndex0 = heidtoindex[he[heindex0].previd];
	int opnextindex0 = heidtoindex[he[opindex0].nextid];

	double *tempvec = new double[3];
	subvec(v[vidtoindex[he[nextindex0].vout]].co, v[vidtoindex[he[opnextindex0].vout]].co, tempvec);

	//double ndot = dot(he[opindex0].n, he[heindex0].n);
	if (dot(tempvec, he[heindex0].n) > 0)
	{
		delete[] tempvec;
		return -1;
	}
	delete[] tempvec;
	return 1;
}

double System::bend_energy(int heindex0)
{
	//cout << " \n\n     normal " << he[heindex0].n[0] << " " << he[heindex0].n[1] << " " << he[heindex0].n[2] << " " <<endl ;
	//cout << "\n in bend_energy edge index is "  << heindex0<< endl;
	int opindex0 = heidtoindex[he[heindex0].opid];
	if (he[heindex0].nextid == -1 || he[heindex0].previd == -1)
	{
		return 0;
	}
	if (he[opindex0].nextid == -1 || he[opindex0].previd == -1)
	{
		return 0;
	}
	//if (is_boundary(he[heindex0].id)>0 || is_boundary(he[heindex0].opid)>0)  { return 0;}
	//cout << "in bend_energy 1111111" << endl;
	double bendE = 0;
	double ndot;
	//cout << "first BEND E IS " << bendE <<endl;
	//int et=he[heindex0].type; // type 0 is always no curvature
	//cout << " EDGE TYPE is " << he[heindex0].type;
	//if (he[heindex0].nextid==-1 || he[heindex0].previd==-1) { return 0; }

	get_normal(he[heindex0].id);
	get_normal(he[heindex0].opid);
	int previndex0 = -1;
	int nextindex0 = -1;
	int nexttype = -1;
	int prevtype = -1;
	int etype = he[heindex0].type;
	int vid0 = -1;
	int opvid0 = -1;
	if (he[heindex0].nextid != -1)
	{
		nextindex0 = heidtoindex[he[heindex0].nextid];
		nexttype = he[nextindex0].type;
		vid0 = he[nextindex0].vout;
	}

	if (he[heindex0].previd != -1)
	{
		previndex0 = heidtoindex[he[heindex0].previd];
		prevtype = he[previndex0].type;
		vid0 = he[previndex0].vin;
	}

	int opnextindex0 = -1;
	int opprevindex0 = -1;
	int opnexttype = -1;
	int opprevtype = -1;
	int opetype = he[opindex0].type;

	if (he[opindex0].nextid != -1)
	{
		opnextindex0 = heidtoindex[he[opindex0].nextid];
		opnexttype = he[opnextindex0].type;
		opvid0 = he[opnextindex0].vout;
	}
	if (he[opindex0].previd != -1)
	{
		opprevindex0 = heidtoindex[he[opindex0].previd];
		opprevtype = he[opprevindex0].type;
		opvid0 = he[opprevindex0].vin;
	}

	//for (vector<HE>::iterator it = g.he.begin() ; it != g.he.end(); it++) {
	//cout << "EDGE index " <<heindex0 <<" id " << he[heindex0].id << " vin " << vidtoindex[he[heindex0].vin] << "vout " << vidtoindex[he[heindex0].vout] <<endl;
	//cout << "      opid " << he[heindex0].opid << " nextid " << he[heindex0].nextid << " previd " << he[heindex0].previd <<endl;
	//cout << "      hevec " << he[heindex0].hevec[0] << " " << he[heindex0].hevec[1]  << " "  << he[heindex0].hevec[2] <<" l is " << he[heindex0].l << endl;
	//cout << "      normal " << he[heindex0].n[0] << " " << he[heindex0].n[1] << " " << he[heindex0].n[2] << " " <<endl ;
	//cout << "edge type " << he[heindex0].type << " op type " << he[heidtoindex[he[heindex0].opid)].type <<endl;
	//cout << " next type" << he[heidtoindex[he[heindex0].nextid)].type << " prev type" << he[heidtoindex[he[heindex0].previd)].type <<endl<<endl;
	//}

	// test for convex
	double *tempvec = new double[3];

	subvec(v[vidtoindex[vid0]].co, v[vidtoindex[opvid0]].co, tempvec);
	//cout << " normal of this edge is " << he[heindex0].n[0] <<" "<< he[heindex0].n[1] << " "<< he[heindex0].n[2] <<endl;
	//cout << " normal of op edge is " << he[opindex0].n[0] <<" "<< he[opindex0].n[1] << " "<< he[opindex0].n[2] <<endl;

	ndot = dot(he[opindex0].n, he[heindex0].n);
	//cout << " after dot normal of this edge is " << he[heindex0].n[0] <<" "<< he[heindex0].n[1] << " "<< he[heindex0].n[2] <<endl;
	//cout << " normal of op edge is " << he[opindex0].n[0] <<" "<< he[opindex0].n[1] << " "<< he[opindex0].n[2] <<endl;
	double theta;
	if (ndot >= 1)
	{
		theta = 0;
	}
	else
	{
		theta = acos(ndot);
	}
	// prevents numerical precision errors
	//double theta = acos(ndot);
	//cout << "ndot is "  << ndot << " theta is " << theta << endl;
	//if (dot(tempvec,he[heindex0].n)<0) {
	//	theta*=-1;
	//}

	int angle0 = get_dihedral_type(etype, nexttype, prevtype, opetype, opnexttype, opprevtype);

	//bendE = kappa[et] * (1-ndot);
	//double theta = acos(ndot);
	//cout << " preferred angle is " << angle0 <<endl;
	//cout << "kappa[0] is " << kappa[0] << endl;

	/*if ((etype == 0 && optype == 3)  || ( etype == 3 && optype == 0 )) { angle0=0;}
	else if ((etype==1 && optype==2) || (etype==2 && optype==1)) {angle0=1;}
	else { cout << "types don't match" <<endl;}*/

	//bendE = .5*kappa[angle0] * (theta - theta0[angle0])*(theta - theta0[angle0]);

	/*if (dot(tempvec, he[heindex0].n) > 0)
	{
		theta=PI+theta;
		//cout <<" convex"<<endl;
		
	}
	bendE = .5*kappa[angle0] * (theta - theta0[angle0])*(theta - theta0[angle0]);*/

	if (theta0[angle0] > 0)
	{
		bendE = kappa[angle0] * (1 - cos(theta - theta0[angle0]));

		if (dot(tempvec, he[heindex0].n) > 0)
		{
			//cout <<"convex" <<endl;
			//theta=PI+theta;
			//bendE = kappa[angle0] * (theta - theta0[angle0])*(theta - theta0[angle0]);
			bendE = kappa[angle0] * (1 - cos(-theta - theta0[angle0]));

			//if (theta<theta0[angle0]) {bendE*=1000; }
			//else {bendE*=100;  }
			bendE *= 1000;
		}
		//bendE = kappa[angle0] * (theta - theta0[angle0])*(theta - theta0[angle0]);
	}
	else
	{
		bendE = kappa[angle0] * (1 - ndot);
	}
	// cout << " convex"<<endl;}
	/** ???? correct for convex**/
	//cout << " angle0 is "<< angle0<<endl;
	//cout << "theta is " << theta<<endl;
	//cout << "BEND E IS " << bendE <<endl;
	if (bendE < 0)
	{
		if(abs(bendE)< 1e-12){
			cout << "WARNING: small negative bending energy. Correcting to zero." << endl;
			bendE = 0.0;
		}
		else{
			cout << "ERROR: BEND E IS " << bendE << endl;
			exit(-1);
		}
	}


	delete[] tempvec;

	return bendE;
}

int System::get_angle_type(int etype, int nexttype)
{
	int angle_type = -1;

	if ((etype == 0 && nexttype == 0) || (etype == 3 && nexttype == 3) || (etype == 3 && nexttype == 0) || (etype == 0 && nexttype == 3))
	{ //(cd-cd)  // T4 and hexamer sheet
		angle_type = 0;
		//cout << "PHI 0 //CD -CD" <<endl;
	}
	else if ((etype == 1 && nexttype == 2))
	{ //(ab-ab)
		angle_type = 1;
		//cout << "PHI 1 //BA-AB " <<endl;
	}
	else if ((etype == 0 && nexttype == 1) || (etype == 3 && nexttype == 1))
	{ //( CD-BA) (DC-BA) (<60 drug doesnt binds)
		angle_type = 2;
		//cout << "PHI 2 //DC-BA" <<endl;
	}
	else if ((etype == 2 && nexttype == 0) || (etype == 2 && nexttype == 3))
	{ //AB-DC  and T3  (=60 drug binds)
		angle_type = 2;
	}

	else
	{
		//cout << "PHI 1 //all other" <<endl;
		//cout << "angle_type other  etype is " << etype << " nexttype is " << nexttype <<endl;
		angle_type = 0;
		//exit(-1);
	}

	return angle_type;
}

int System::get_dihedral_type(int etype, int nexttype, int prevtype, int opetype, int opnexttype, int opprevtype)
{
	int angle0 = -1; //theta0[0]/2;
	//CD-BA-AB :: DC-BA-AB in T3
	if (((etype == 0 || etype == 3) && nexttype == 1 && prevtype == 2) && ((opetype == 3 || opetype == 0) && opnexttype == 1 && opprevtype == 2))
	{
		angle0 = 0;
	}
	// BA-AB-CD :: AB-CD-AB //T3 and T4 5fold

	else if ((etype == 1 && nexttype == 2 && (prevtype == 0 || prevtype == 3)) && (opetype == 2 && (opnexttype == 0 || opnexttype == 3) && opprevtype == 1))
	{
		angle0 = 1;
		//cout <<"/ BA-AB-CD :: AB-CD-BA" <<endl;
	}
	//AB-AB-CD :: CD-AB-AB

	else if ((etype == 2 && (nexttype == 0 || nexttype == 3) && prevtype == 1) && (opetype == 1 && opnexttype == 2 && (opprevtype == 0 || opprevtype == 3)))
	{
		angle0 = 1;
		//cout <<"/ BA-AB-CD :: AB-CD-BA" <<endl;
	}

	else if ((etype == 0 && nexttype == 1 && prevtype == 2) && (opetype == 3 && opnexttype == 3 && opprevtype == 3))
	{ //AB-AB-CD :: CD-CD-CD
		angle0 = 0;
		//cout <<"//CD_BA_AB :: CD-CD-CD"<<endl;
	}
	else if ((etype == 3 && nexttype == 3 && prevtype == 3) && (opetype == 0 && opnexttype == 1 && opprevtype == 2))
	{ // CD-CD-CD :: CD-AB-AB
		angle0 = 0;
		//cout <<"// CD-CD-CD :: CD-BA-AB  "<<endl;
	}

	// are these necessary???->?????????
	else if ((etype == 3 && nexttype == 1 && prevtype == 2) && (opetype == 0 && opnexttype == 0 && opprevtype == 0))
	{ //AB-AB-CD :: CD-CD-CD
		angle0 = 0;
		//cout <<"//CD_BA_AB :: CD-CD-CD"<<endl;
	}
	else if ((etype == 0 && nexttype == 0 && prevtype == 0) && (opetype == 3 && opnexttype == 1 && opprevtype == 2))
	{ // CD-CD-CD :: CD-AB-AB
		angle0 = 0;
		//cout <<"// CD-CD-CD :: CD-BA-AB  "<<endl;
	}

	else if (((etype == 0 || etype == 3) && (nexttype == 0 || nexttype == 3) && (prevtype == 0 || prevtype == 3)) && ((opetype == 3 || opetype == 0) && (opnexttype == 0 || opnexttype == 3) && (opprevtype == 0 || opprevtype == 3)))
	{
		angle0 = 3; //should this be 3 instead?
	}

	else
	{
		//cout << " etype " <<  etype << " optype " << opetype <<endl;
		angle0 = 3;
		//cout << "//all other   "<<endl;
	}

	return angle0;
}

double System::dimer_bend_energy(int heindex0)
{
	if (he[heindex0].nextid == -1)
	{
		return 0;
	}

	double DbendE;
	int nextindex = heidtoindex[he[heindex0].nextid];
	//cout << "nextindex: " << nextindex<<endl;
	int opindex = heidtoindex[he[heindex0].opid];
	//cout << "opindex: " << opindex<<endl;
	update_half_edge(he[opindex].id);
	update_half_edge(he[nextindex].id);
	double ndot = (dot(he[opindex].hevec, he[nextindex].hevec) / (he[opindex].l * he[nextindex].l));
	//cout << "ndot "<<ndot<<endl;
	//if (ndot<-.9) { cout <<" not accepted triangle edge he[opindex].hevec "<<he[opindex].hevec[0] <<endl; exit(-1);}
	if (ndot > 1)
	{
		ndot = 1;
	}
	double phi = acos(ndot);
	//cout <<phi<< " is phi "<<endl;
	int phitype = -1;
	int etype = he[heindex0].type;
	int nexttype = he[nextindex].type;
	phitype = get_angle_type(etype, nexttype);

	double kPhi = kappaPhi[phitype];
	//if (he[nextindex].din==1) kPhi*=10;
	if ((is_boundary(he[heindex0].id)>0) && (phi < phi0[phitype]))
	{
		kPhi /= 5;
	}
	//DbendE = kPhi * (1 - cos(phi - phi0[phitype])); // }
	DbendE = .5 * kPhi * (phi - phi0[phitype]) * (phi - phi0[phitype]);
	//if (phi<phi0[phitype]) { DbendE*=.5; }
	//else {DbendE= kPhi*.1 * (1 - cos(phi-phi0[phitype]));}
	if (DbendE < 0)
	{
		cout << "DBEND E IS " << DbendE << endl;
		exit(-1);
	}
	return DbendE;
}

double System::compute_bind_energy()
{
	double tot_bind = 0;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		if (it->nextid != -1)
		{
			int nextid = heidtoindex[it->nextid];
			tot_bind += find_dg(it->type, he[nextid].type, he[nextid].din);
		}
	}
	return tot_bind;
}

double System::compute_energy()
{
	double tot_eng = 0;
	//update_normals();
	//for (int i=0; i<he.size(); i++) {
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		int heindex0 = heidtoindex[it->id];
		// add the contribution from stretching the bonds
		tot_eng += stretch_energy(heindex0) * .5;
		//cout << " edge i "  << i << " stretch E " << stretch_energy(i) <<endl;
		// compute the normal vectors for the triangles along edge i
		double temp = bend_energy(heindex0) * .5;
		//cout << " edge i "  << i << " bend E " << bend_energy(i) <<endl;
		//cout << "i is " << i  << " + stretch total energy is" << tot_eng <<endl;
		tot_eng += temp;
		//cout << "i is " << i  << " + dbend total energy is" << tot_eng <<endl;
		double temp2 = dimer_bend_energy(heindex0);
		tot_eng += temp2;
	}
	return tot_eng; // double count
}

double System::monomer_energy(int heid0)
{
	//heid0 is on the boundary
	int heindex0 = heidtoindex[heid0];
	double etot = stretch_energy(heindex0);
	int heopindex0 = heidtoindex[he[heindex0].opid];
	int nextindex0 = heidtoindex[he[heopindex0].nextid];
	int previndex0 = heidtoindex[he[heopindex0].previd];
	if (nextindex0 == -1)
	{
		cout << " no other side !!!!!" << endl;
		exit(-1);
		return etot;
	}
	etot += bend_energy(nextindex0);
	if (previndex0 == -1)
	{
		cout << " no other side !!!!!" << endl;
		exit(-1);
		return etot;
	}
	//etot+=bend_energy(nextindex0);
	etot += bend_energy(previndex0);

	return (etot);
}

double System::dimer_energy(int heid0, int heid1)
{
	//cout << "in dimer energy" << endl;
	int heindex0 = heidtoindex[heid0];
	int heindex1 = heidtoindex[heid1];
	double etot = stretch_energy(heindex0);
	etot += stretch_energy(heindex1);
	int heid2 = -1;
	//int heopindex0 = heidtoindex[he[heindex0].opid);
	//int heopindex1 = heidtoindex[he[heindex1].opid);
	if (he[heindex0].vin == he[heindex1].vout)
	{
		heid2 = he[heindex0].nextid;
	}
	else if (he[heindex0].vout == he[heindex1].vin)
	{
		heid2 = he[heindex0].previd;
	}
	if (heid2 == -1)
	{
		cout << " in dimer energy !!!!!! no bend " << endl;
		exit(-1);
		return etot;
	}
	etot += bend_energy(heidtoindex[heid2]);
	return (etot);
}

double System::vertex_energy(int vid0)
{
	double v_eng = 0;
	int vindex0 = vidtoindex[vid0];
	//cout << "vertex_energy vindex0" << vindex0 <<endl;
	for (vector<int>::iterator ithe = v[vindex0].hein.begin(); ithe != v[vindex0].hein.end(); ++ithe)
	{
		int heindex = heidtoindex[*ithe];

		v_eng += stretch_energy(heindex);
		//cout << "vertex_energy heindex0 " << heindex << "stretch energy        " << stretch_energy(heindex) << endl;
		v_eng += bend_energy(heindex);
		//cout << "vertex_energy heindex0 " << heindex << "bend energy           " << bend_energy(heindex) << endl;
		v_eng += dimer_bend_energy(heindex);
		//cout << "vertex_energy heindex0 " << heindex << "dimer bend energy     " << dimer_bend_energy(heindex) << endl;

		if (he[heindex].previd != -1)
		{

			int previndex = heidtoindex[he[heindex].previd];
			v_eng += dimer_bend_energy(previndex);
			//cout << "vertex_energy previndex " << previndex << "dimer bend energy     " <<dimer_bend_energy(previndex) <<endl;
			//if (is_boundary(he[heindex].previd)<0) {
			v_eng += bend_energy(previndex);
			//cout << "vertex_energy previndex " << previndex << "bend energy          " <<bend_energy(previndex) <<endl;
			//}
		}
		if (he[heindex].nextid != -1)
		{
			int nextindex = heidtoindex[he[heindex].nextid];
			v_eng += dimer_bend_energy(nextindex);
			//cout << "vertex_energy nextindex " << nextindex << "dimer bend energy      " << dimer_bend_energy(nextindex) <<endl;
		}
		/* in case of existance of bound surface add it */
		if (is_boundary(he[heindex].opid) > 0)
		{
			int opindex = heidtoindex[he[heindex].opid];
			v_eng += dimer_bend_energy(opindex);
			//cout << "vertex_energy opindex " << opindex << "dimer bend energy           " <<dimer_bend_energy(opindex) <<endl;
			if (he[opindex].nextid != -1)
			{
				int nextopindex = heidtoindex[he[opindex].nextid];
				v_eng += bend_energy(nextopindex);
				//cout << "vertex_energy nextopindex " << nextopindex << "bend energy              " <<bend_energy(opindex) <<endl;
			}
		}
	}

	//cout <<"v_eng " << v_eng <<endl;
	return v_eng;
}

/*void System::get_prev_fusion_heid(int heidsurf0){ //not used
	//prev_fusion_heid
	int heindexsurf=heidtoindex[heidsurf0];
	int vid_in = he[heindexsurf].vin; //if this is next
	int vindex_in=vidtoindex[vid_in];
	

	if (v[vindex_in].vneigh.size()>0) {
		for (vector<int>::iterator itv = v[vindex_in].vneigh.begin(); itv != v[vindex_in].vneigh.end(); ++itv){ //loop over neighbors
			int itvindex=vidtoindex[*itv];
			if (veclen(v[vindex_in].co,v[itvindex].co)<xi) { //find close neighbor
				if (v[itvindex].doubleboundary==-1){  // not a doubleboundary vertex
					int heindex_prev=heidtoindex[v[itvindex].hesurfinid]; // this he could be he_prev
					
					int opid_prev=he[heindex_prev].opid;
					//check the angle:
					double cangle = dot(he[heidtoindex[opid_prev]].hevec, he[heindexsurf].hevec) / (he[heidtoindex[opid_prev]].l, he[heindexsurf].l);
					
					if (cangle > .2 ){ //&& not_cross_edge(he[heindexsurf].id, he[heindex_prev].id) > 0){
						if ((connected(he[heindexsurf].vout, he[heindex_prev].vin) >0) && (is_bond_vboundary(he[heindexsurf].vout) || is_bond_vboundary(he[heindex_prev].vin))) {
							he[heindexsurf].prev_wedge_fusion_heid=he[heindex_prev].id;
						}
						else
						{
							he[heindexsurf].prev_fusion_heid=he[heindex_prev].id;
						}
						//he[heindex_prev].next_fusion_heid=he[heindexsurf].id;
						//if (connected(he[heindexsurf].vout, he[heindex_prev].vin) >0) { //now update fusion_vid //maybe not?
						//	v[vidtoindex[vid_in]].fusion_vid=*itv;
						//	v[vidtoindex[*itv]].fusion_vid=vid_in;
					}
					
				}
			}
		}
	}
}*/

/****************get_next_fusion_heid ****************/
/* find close vertex from neighborlist of vout of the edge */
/* if the outgoing edge of that vertx has correct angle that consider half_edge  */
/* if one of the half edges is bond and vertices on the other ends are not connected -> wedge_fusion_heid */
/* otherwise if none of the two are bond on the other end,  fusion_heid*/

void System::get_next_fusion_heid(int heidsurf0)
{

	//next_fusion_heid
	int heindexsurf = heidtoindex[heidsurf0];
	int opindexsurf = heidtoindex[he[heindexsurf].opid];
	//cout << "00 01" <<endl;
	if (heindexsurf == -1)
	{
		cout << "00 erroe in get_next_fusion_heid" << endl;
		exit(-1);
	}

	int vid_out = he[heindexsurf].vout;
	int vindex_out = vidtoindex[vid_out];
	//cout << "00 in get_next_fusion_heid for heid "<< heidsurf0 <<endl;
	//cout << "00 in get_next_fusion_heid vid_out is  "<< vid_out <<endl;
	//if vout has neighbors, check each neighbor vertex
	/* heindexsurf -> vout   */

	if (v[vindex_out].vneigh.size() > 0 && v[vindex_out].doubleboundary == -1)
	{
		//cout << "00 in get_next_fusion_heid for heid "<< heidsurf0 <<endl;
		//cout << "00 in get_next_fusion_heid vid_out is  "<< vid_out <<endl;
		//cout<< "00 in get_next_fusion_heid number of neighbors are "<< v[vindex_out].vneigh.size()<<endl;
		//loop over neighbors
		/* heindexsurf -> vout -> vneigh (close but not connected) */
		for (vector<int>::iterator itv = v[vindex_out].vneigh.begin(); itv != v[vindex_out].vneigh.end(); ++itv)
		{
			//cout <<endl<< "00 03 in get_next_fusion_heid vid_neigh is  "<< *itv <<endl;
			int itvindex = vidtoindex[*itv];

			//find close neighbor , size of hein should be <6
			//next_connected_boundary(vid_out, *itv)<0 &&
			if ((veclen(v[vindex_out].co, v[itvindex].co) < xi) && (v[vindex_out].hein.size() + v[itvindex].hein.size()) < 7)
			{
				//cout << "00 04 veclen(v[vindex_out].co,v[itvindex].co"<< veclen(v[vindex_out].co,v[itvindex].co) <<endl;
				// not a doubleboundary vertex
				if (v[itvindex].doubleboundary == -1)
				{
					// choose the out going halfedge that can be the heid_next for fusion_heid
					/* heindexsurf -> vout -> vneigh (close but not connected) -> heboundaryoutid */

					int heindex_next = heidtoindex[v[itvindex].heboundaryoutid];
					//cout << "00 05in get_next_fusion_heid v[itvindex].heboundaryoutid is "<< v[itvindex].heboundaryoutid <<endl;
					//check the angle between opposit of two half edges:
					double cangle = dot(he[opindexsurf].hevec, he[heindex_next].hevec) / (he[opindexsurf].l, he[heindex_next].l);
					//cout << "00 06 check the angle between opposit of two half edges" << cangle << endl;
					//cout << "00 07 check boundary index of two half edges, he[heindex_next].boundary_index " << he[heindex_next].boundary_index << endl;
					//cout << "00 07 check boundary index of two half edges, he[heindexsurf].boundary_index " << he[heindexsurf].boundary_index << endl;
					if (he[heindex_next].boundary_index == he[heindexsurf].boundary_index && cangle > .2)
					{ // && not_cross_edge(he[heindexsurf].id, he[heindex_next].id) > 0){
						//cout << "00 08 he[heindexsurf].nextid " << he[heindexsurf].nextid << endl;
						//cout << "00 08 he[heindex_next].previd " << he[heindex_next].previd << endl;
						// if one of the half edges is bond and vertices on the other ends are not connected -> wedge_fusion_heid
						if ((he[heindexsurf].previd != -1 || he[heindex_next].nextid != -1) && connected(he[heindexsurf].vin, he[heindex_next].vout) > 0)
						{
							//cout << "00 connected " << he[heindexsurf].vin << " and " <<  he[heindex_next].vout << " is " << connected(he[heindexsurf].vin, he[heindex_next].vout) <<endl;
							he[heindexsurf].next_wedge_fusion_heid = he[heindex_next].id;
							//cout << "00 07" <<" heidsurf0 "<<heidsurf0<< " he[heindexsurf].next_wedge_fusion_heid "<< he[heindexsurf].next_wedge_fusion_heid << endl;
						}
						//if none of the two are bond on the other end,  fusion_heid
						else if (he[heindexsurf].previd == -1 && he[heindex_next].nextid == -1 && connected(he[heindexsurf].vin, he[heindex_next].vout) < 0)
						{
							//cout << "00 08" <<endl;
							he[heindexsurf].next_fusion_heid = he[heindex_next].id;
							//cout << "00 07" <<" heidsurf0 "<<heidsurf0<< " he[heindexsurf].next_fusion_heid "<< he[heindexsurf].next_fusion_heid << endl;
						}
						//he[heindex_next].prev_fusion_heid=he[heindexsurf].id;
						//if (connected(he[heindexsurf].vin, he[heindex_next].vout) >0) { //maybe not!
						//	v[vidtoindex[vid_out]].fusion_vid=*itv;
						//	v[vidtoindex[*itv]].fusion_vid=vid_out;
						//}
					}
				}
			}
		}
	}
}

/*int System::get_fusion_vid(int vidsurf0){

	if (is_bond_vboundary(vidsurf0)>0)  { return -1;} 
	//cout << "in get_fusion vid for vid0 " << vidsurf0 <<endl;   
    int vsurfindex0=vidtoindex[vidsurf0];
	//cout << "vindex is " << vsurfindex0 <<endl;

	//TESTNEW WAY
	if  (v[vsurfindex0].vneigh.size()==0) { return -1;}
	
	int vhecount=0; // prevent 7 fold 
	for (vector<int>::iterator it = v[vsurfindex0].hein.begin(); it != v[vsurfindex0].hein.end(); ++it)
	{	
		vhecount++;
	}
	

	
	int hesurfindextemp=-1;
	int vsurfindextemp=vsurfindex0;

	for (int i=0; i<3; i++){
		//cout << "hesurfinid " << v[vsurfindextemp].hesurfinid <<endl;
		
		if (v[vsurfindextemp].hesurfinid==-1) { cout <<"something is wrong for this ! " << endl; exit(-1);}
		
		hesurfindextemp=heidtoindex[v[vsurfindextemp].hesurfinid];
		//cout << "hesurfindextemp " << hesurfindextemp << " id  " << he[hesurfindextemp].id <<endl;
		vsurfindextemp=vidtoindex[he[hesurfindextemp].vin];
		//cout << "vsurfindextemp " << vsurfindextemp << " vid " << v[vsurfindextemp].vid  <<endl;
	}
	for (vector<int>::iterator it = v[vsurfindextemp].hein.begin(); it != v[vsurfindextemp].hein.end(); ++it){	
		vhecount++;
	}
	if (vhecount>6) { return -1;}


	if (is_bond_vboundary(v[vsurfindextemp].vid)>0) { return -1;}
	if (connected(v[vsurfindextemp].vid, vidsurf0) >0) {return -1;}
	double d= veclen(v[vsurfindex0].co, v[vsurfindextemp].co);
    if (vsurfindextemp==vsurfindex0) { cout << " something went wrong " <<endl; exit(-1);}
    //cout << "vertices distance is " << d << endl;
    
    // temp restrict number of bonds in fusion
	if (d < (xi) ){
        return v[vsurfindextemp].vid;
    }

	return -1;
}*/

void System::update_fusion_pairs_he()
{

	//clear fusionhe (vector of all fusion edges)
	//cout <<"in update fusionpair "<<endl;
	if (fusionhe.size() > 0)
	{
		fusionhe.clear();
	}
	if (fusionwedgehe.size() > 0)
	{
		fusionwedgehe.clear();
	}
	// set all fusion_heid_nex_prev=-1

	for (vector<int>::iterator it = boundary.begin(); it != boundary.end(); ++it)
	{
		//cout << "setting pairs for " << *it <<endl;
		he[heidtoindex[*it]].next_fusion_heid = -1;
		he[heidtoindex[*it]].prev_fusion_heid = -1;
		he[heidtoindex[*it]].next_wedge_fusion_heid = -1;
		he[heidtoindex[*it]].prev_wedge_fusion_heid = -1;
	}
	// go over all boundary edges
	//update next_fusion_heid for each vertex

	for (vector<int>::iterator it = boundary.begin(); it != boundary.end(); ++it)
	{
		//cout << "setting next_fusion_heid for " << *it <<endl;
		// only update if fusion_vid==-1
		int heinddex0 = heidtoindex[*it];
		if (he[heinddex0].next_fusion_heid == -1 && he[heinddex0].next_wedge_fusion_heid == -1)
		{
			get_next_fusion_heid(*it);

			// regular fusion
			int temp_next_fusion_heid = he[heinddex0].next_fusion_heid;
			//cout << "temp_next_fusion_heid " << temp_next_fusion_heid <<endl;
			if (temp_next_fusion_heid != -1)
			{
				if (he[heidtoindex[temp_next_fusion_heid]].prev_fusion_heid == -1)
				{
					//cout << "heid is" << *it <<endl;
					//cout << "temp_next_fusion_heid fusion pair!" << temp_next_fusion_heid <<endl;

					he[heidtoindex[temp_next_fusion_heid]].prev_fusion_heid = *it;
					fusionhe.push_back(*it);
					fusionhe.push_back(temp_next_fusion_heid);
				}
				else
				{
					he[heinddex0].next_fusion_heid = -1;
				}
			}
			// wedeg fusion
			int temp_next_wedge_fusion_heid = he[heinddex0].next_wedge_fusion_heid;
			//cout << "temp_next_wedge_fusion_heid" << temp_next_wedge_fusion_heid <<endl;
			if (temp_next_wedge_fusion_heid != -1)
			{
				if (he[heidtoindex[temp_next_wedge_fusion_heid]].prev_wedge_fusion_heid == -1)
				{
					//cout << "heid is" << *it <<endl;
					//cout << "temp_next_fusion_heid fusion pair!" << temp_next_fusion_heid <<endl;

					he[heidtoindex[temp_next_wedge_fusion_heid]].prev_wedge_fusion_heid = *it;

					fusionwedgehe.push_back(*it);
					fusionwedgehe.push_back(temp_next_wedge_fusion_heid);
				}
				else
				{
					he[heinddex0].next_wedge_fusion_heid = -1;
				}
			}
		}
	}

	//temporary double check  this needs an update in function "get_prev_fusion_heid(*it);""
	/*for (vector<int>::iterator it = boundary.begin(); it != boundary.end(); ++it)
	{
		// only update if fusion_vid==-1
		if (he[heidtoindex[*it]].prev_fusion_heid!=-1) {
			int temp_prev_fusion_heid=get_prev_fusion_heid(*it);
			if (he[heidtoindex[temp_prev_fusion_heid]].next_fusion_heid!=*it) {
				cout << "what is wrong with fusion heid" <<endl;
			}
			
			
		}

	}*/
}

/*
void System::update_fusion_pairs(){


	//clear fusionv (vector of all fusion vertices)
	if (fusionv.size()>0) {
		fusionv.clear();
	}

	// set all fusion_vid=-1
	for (vector<int>::iterator it = boundaryv.begin(); it != boundaryv.end(); ++it)
	{
		v[vidtoindex[*it]].fusion_vid=-1;

	}
	// go over all boundary vertices
	//update fusion_vid for each vertex 
	//update fusionv vector of all 
	

	for (vector<int>::iterator it = boundaryv.begin(); it != boundaryv.end(); ++it)
	{
		// only update if fusion_vid==-1
		if (v[vidtoindex[*it]].fusion_vid==-1) {
			int tempfusionvid=get_fusion_vid(*it);
			
			
			if (tempfusionvid!=-1 && (v[vidtoindex[tempfusionvid]].fusion_vid)==-1) {
				//cout << "vid is" << *it <<endl;
				//cout << "tempfusionvid fusion pair!" << tempfusionvid <<endl;
				v[vidtoindex[*it]].fusion_vid=tempfusionvid;
				v[vidtoindex[tempfusionvid]].fusion_vid=*it;
				fusionv.push_back(*it);
				fusionv.push_back(tempfusionvid);
			}
		}

	}

}*/

void System::save_vtx(int vid0, VTX *tempvtx)
{

	int vindex0 = vidtoindex[vid0];

	tempvtx->co[0] = v[vindex0].co[0];
	tempvtx->co[1] = v[vindex0].co[1];
	tempvtx->co[2] = v[vindex0].co[2];

	for (vector<int>::iterator ithe = v[vindex0].hein.begin(); ithe != v[vindex0].hein.end(); ++ithe)
	{
		tempvtx->hein.push_back(*ithe);
	}
	for (vector<int>::iterator itv = v[vindex0].vneigh.begin(); itv != v[vindex0].vneigh.end(); ++itv)
	{
		tempvtx->vneigh.push_back(*itv);
	}
	//tempvtx->fusion_vid=v[vindex0].fusion_vid;
	tempvtx->hein = v[vindex0].hein;
	tempvtx->doubleboundary = v[vindex0].doubleboundary;
	//tempvtx->hesurfinid=v[vindex0].hesurfinid;
	tempvtx->vid = -1; //decide on this later
}

void subvec(double *vinit, double *vfin, double *vec)
{
	vec[0] = vfin[0] - vinit[0];
	vec[1] = vfin[1] - vinit[1];
	vec[2] = vfin[2] - vinit[2];
}

void addvec(double *vinit, double *vfin, double *vec)
{
	vec[0] = vinit[0] + vfin[0];
	vec[1] = vinit[1] + vfin[1];
	vec[2] = vinit[2] + vfin[2];
}

void multvec(double *vinit, double scalar, double *vec)
{
	vec[0] = vinit[0] * scalar;
	vec[1] = vinit[1] * scalar;
	vec[2] = vinit[2] * scalar;
}

void centvec(double *vinit, double *vfin, double *vec)
{
	vec[0] = (vinit[0] + vfin[0]) / 2;
	vec[1] = (vinit[1] + vfin[1]) / 2;
	vec[2] = (vinit[2] + vfin[2]) / 2;
}

double veclen(double *vinit, double *vfin)
{
	double *vec = new double[3];
	vec[0] = vfin[0] - vinit[0];
	vec[1] = vfin[1] - vinit[1];
	vec[2] = vfin[2] - vinit[2];
	double vlen = norm(vec);
	delete[] vec;
	return (vlen);
}

double norm(double *v)
{
	return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

double dot(double *v1, double *v2)
{
	return v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2];
}

void cross(double *v1, double *v2, double *res)
{
	res[0] = v1[1] * v2[2] - v1[2] * v2[1];
	res[1] = v1[2] * v2[0] - v1[0] * v2[2];
	res[2] = v1[0] * v2[1] - v1[1] * v2[0];
}

void randvec(double *v, gsl_rng *r)
{
	double psi1 = gsl_rng_uniform(r);
	double psi2 = gsl_rng_uniform(r);
	double theta = 2 * M_PI * psi2;
	double phi = acos(1 - 2 * psi1);
	v[0] = sin(phi) * cos(theta);
	v[1] = sin(phi) * sin(theta);
	v[2] = cos(phi);
	//cout <<"v[0] is " << v[0] <<endl;
	//cout << " norm v in randvec " <<norm(v)<<endl;

	//double vlen=norm(v);
	//v[0]/=vlen;
	//cout <<"normalized v[0] is  " << v[0] <<endl;
	//v[1]/=vlen;
	//v[2]/=vlen;
}


void System::update_geometry_parameters()
{
	NAB=0;
	NAB_in = 0;
	NCD_Hex = 0;
	NCD_other = 0;
	NCD_T3 = 0;
	NCD_T4 = 0;
	NCD_T3_in = 0;
	NCD_T4_in = 0;
	Nv_in = 0;
	Nhe_in = 0;
	Nv5 =0;
	Nv6=0;
	//cout <<"in dump  initialization"<<endl;
	for (vector<HE>::iterator it = he.begin(); it != he.end(); ++it)
	{
		//if (it->type==0) NCD++;
		int heindex0 = heidtoindex[it->id];
		int etype = he[heindex0].type;

		int nexttype = -1;
		int prevtype = -1;

		if (it->nextid != -1)
			nexttype = he[heidtoindex[it->nextid]].type;
		if (it->previd != -1)
			prevtype = he[heidtoindex[it->previd]].type;

		int opindex0 = heidtoindex[it->opid];
		int opetype = he[opindex0].type;

		int opnexttype = -1;
		int opprevtype = -1;
		//cout <<"in dump  here 000"<<endl;
		if (he[opindex0].nextid != -1)
			opnexttype = he[heidtoindex[he[opindex0].nextid]].type;
		if (he[opindex0].previd != -1)
			opprevtype = he[heidtoindex[he[opindex0].previd]].type;
		//cout <<"in dump  here 011"<<endl;
		//consider only the internal structure

		if ((etype == 1) || (etype == 2))
			NAB++;


		if (((etype == 0 || etype == 3) && nexttype == 1 && prevtype == 2) && ((opetype == 3 || opetype == 0) && opnexttype == 1 && opprevtype == 2))
				//cout <<"in dump  here 013"<<endl;
				NCD_T3 += 1; //CD-BA-AB :: DC-BA-AB in T3
			else if (((etype == 0 || etype == 3) && nexttype == 1 && prevtype == 2) && (opetype == 3 || opetype == 0) && (opnexttype == 0 || opnexttype == 3) && (opprevtype == 0 || opprevtype == 3))
				//cout <<"in dump  here 014"<<endl;
				NCD_T4 += 1; //CD_BA_AB :: CD-CD-CD"<<endl;
			else if ((etype == 0 || etype == 3) && (nexttype == 0 || nexttype == 3) && (prevtype == 0 || prevtype == 3) && ((opetype == 3 || opetype == 0) && opnexttype == 1 && opprevtype == 2))
				//cout <<"in dump  here 015"<<endl;
				NCD_T4 += 1; // CD-CD-CD :: CD-AB-AB
			else if (((etype == 0 || etype == 3) && (nexttype == 0 || nexttype == 3) && (prevtype == 0 || prevtype == 3)) && ((opetype == 3 || opetype == 0) && (opnexttype == 0 || opnexttype == 3) && (opprevtype == 0 || opprevtype == 3)))
				//cout <<"in dump  here 016"<<endl;
				NCD_Hex += 1;
			else if ((etype == 0 || etype == 3))
				//cout <<"in dump  here 017"<<endl;
				NCD_other += 1;

		if (he[heindex0].nextid != -1 && he[opindex0].nextid != -1 && v[vidtoindex[he[heidtoindex[he[heindex0].nextid]].vout]].hein.size() > 2 && v[vidtoindex[he[heidtoindex[he[opindex0].nextid]].vout]].hein.size() > 2)
		{
			//cout <<"in dump  here 012"<<endl;
			
			if (((etype == 0 || etype == 3) && nexttype == 1 && prevtype == 2) && ((opetype == 3 || opetype == 0) && opnexttype == 1 && opprevtype == 2))
				//cout <<"in dump  here 013"<<endl;
				NCD_T3_in += 1; //CD-BA-AB :: DC-BA-AB in T3
			else if (((etype == 0 || etype == 3) && nexttype == 1 && prevtype == 2) && (opetype == 3 || opetype == 0) && (opnexttype == 0 || opnexttype == 3) && (opprevtype == 0 || opprevtype == 3))
				//cout <<"in dump  here 014"<<endl;
				NCD_T4_in += 1; //CD_BA_AB :: CD-CD-CD"<<endl;
			else if ((etype == 0 || etype == 3) && (nexttype == 0 || nexttype == 3) && (prevtype == 0 || prevtype == 3) && ((opetype == 3 || opetype == 0) && opnexttype == 1 && opprevtype == 2))
				//cout <<"in dump  here 015"<<endl;
				NCD_T4_in += 1; // CD-CD-CD :: CD-AB-AB
		}

		if (v[vidtoindex[it->vin]].hein.size() > 2 && v[vidtoindex[it->vout]].hein.size() > 2)
		{
			Nhe_in++;
			if ((etype == 1) || (etype == 2))
				NAB_in++;

		}
	}

	NAB /= 2;
	NCD_T4 /= 2;
	NCD_T3 /= 2;
	NCD_T4_in /= 2;
	NCD_T3_in /= 2;
	NCD_Hex /= 2;
	NCD_other /= 2;
	Nhe_in /= 2;
	NAB_in /=2;


	for (vector<VTX>::iterator it = v.begin(); it != v.end(); ++it)
	{
		if (it->hein.size()>2) Nv_in++;
		if (is_vboundary(it->vid)<0) {
			if (it->hein.size()==6) Nv6++;
			else if (it->hein.size()==5) Nv5++;
		}
	}
	
}


void rotatevec(double *vec, double *axis, double angle, double *vec2)
{
	double vx, vy, vz, ex, ey, ez, nm; //,vxr,vyr,vzr;
	vx = vec[0];
	vy = vec[1];
	vz = vec[2];
	//finding normalized vector
	ex = axis[0];
	ey = axis[1];
	ez = axis[2];

	//cout << "hevec is" << he[heindex0].hevec[0] << " " << he[heindex0].hevec[1] << " " << he[heindex0].hevec[2] <<endl;
	nm = norm(axis);
	ex /= nm;
	ey /= nm;
	ez /= nm;
	double ct = cos(angle);
	double st = sin(angle);
	double mct = 1 - cos(angle);
	//rotating
	vec2[0] = vx * (ct + ex * ex * mct) + vy * (ex * ey * mct - ez * st) + vz * (ex * ez * mct + ey * st);
	vec2[1] = vx * (ey * ex * mct + ez * st) + vy * (ct + ey * ey * mct) + vz * (ey * ez * mct - ex * st);
	vec2[2] = vx * (ez * ex * mct - ey * st) + vy * (ez * ey * mct + ex * st) + vz * (ct + ez * ez * mct);
}


void read_points(System &g)
{

	char filename[80];
	sprintf(filename, "points.txt");
	char temp1[20], temp2[20], temp0[20];
	//g.lenpoints=200000;
	FILE *file;
	file = fopen(filename, "r");
	
	int x=-1;
	for (int i = 0; i < g.lenpoints; i++)
	{

		x = fscanf(file, "%s %s %s\n", temp0, temp1, temp2);
		if (x==-1){
			cout <<"error in read points" <<endl;
			exit(-1);
		}
		g.dist_points[i][0] = atof(temp0);
		g.dist_points[i][1] = atof(temp1);
		g.dist_points[i][2] = atof(temp2);
		
	}
	
	fclose(file);
}



void read_lammps_data(System &g, char filename[])
{

	int fNv = 42;
	int fNe = 240;
	//float v[Nv][3];
	//int edge[Ne][2];
	//int etype[Ne];
	char s[100];
	char index[5], vtype[5], temp1[20], temp2[20], temp0[20];
	char TT[] = "Bonds";
	char AA[] = "Atoms";
	//int hetype=0;
	//int vin=-1;
	//int vout=-1;
	FILE *file;
	file = fopen(filename, "r");
	int x = 0;
	while (fscanf(file, "%s", s) == 1)
	{
		if (strcmp(s, AA) == 0)
		{
			break;
		}
	}
	double *vec = new double[3];
	for (int i = 0; i < fNv; i++)
	{

		x = fscanf(file, "%s %s %s %s %s\n", index, vtype, temp0, temp1, temp2);

		vec[0] = atof(temp0);
		vec[1] = atof(temp1);
		vec[2] = atof(temp2);
		//fprintf(stderr,"%s %s %s %s %s\n" ,index,vtype ,temp0,temp1,temp2);
		g.add_vertex(vec);
		//fprintf(stderr, "%d  %f %f %f \n",i, g.v[i][0],g.v[i][1],g.v[i][2]);
	}
	delete[] vec;
	//fprintf(stdout, "read all Vertices\n graph has %d vertices", g.Nv);

	cout << "now edges" << endl;
	while (fscanf(file, "%s", s) == 1)
	{ //s[0]!='1') {
		if (strcmp(s, TT) == 0)
		{
			break;
		}
	}
	for (int i = 0; i < fNe; i++)
	{
		x = fscanf(file, "%s %s %s %s\n", index, temp0, temp1, temp2);
		//fprintf(stderr,"%s %s %s %s \n" ,index,btype ,temp0,temp1);
		//g.e[i][0]=atoi(temp0)-1;
		//g.e[i][1]=atoi(temp1)-1;
		//g.etype[i]=atoi(btype);
		//if (atoi(btype)==1) {
		//fetype=2;
		//} else {
		//fetype=0;
		//}
		g.add_half_edge_type(atoi(temp1) - 1, atoi(temp2) - 1, atoi(temp0) - 1, -1);
		//fprintf(stderr, "add edge %d  %d %d %d\n",i,atoi(temp1)-1, atoi(temp2)-1,atoi(temp0)-1 );
		//cout << i <<endl;
	}
	//int previd0=-1;
	//int nextid0=-1;
	cout << "unused x" << x << endl;

	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); ++it)
	{
		g.update_half_edge(it->id);
	}
	//SEt prevoius next
	int Nt = 0;
	vector<HE>::iterator it = g.he.begin();
	//if (it==g.he.end()) { break;}
	if (!(it->nextid != -1 && it->previd != -1))
	{
		vector<HE>::iterator nextit = g.he.begin();
		while (true)
		{
			//cout << (nextit->id)<<endl;
			if (nextit == g.he.end())
			{
				break;
			}
			if (!(nextit->nextid != -1 && nextit->previd != -1))
			{
				vector<HE>::iterator previt = g.he.begin();
				while (true)
				{
					//cout << (previt->id)<<endl;
					if (previt == g.he.end())
					{
						break;
					}
					if (!(previt->nextid != -1 && previt->previd != -1))
					{
						if (it->vout == nextit->vin && nextit->vout == previt->vin && previt->vout == it->vin)
						{
							g.set_prev_next(it->id, previt->id, nextit->id);
							g.set_prev_next(previt->id, nextit->id, it->id);
							g.set_prev_next(nextit->id, it->id, previt->id);
							//cout << "set prev_next " << it->id << " "<< previt->id<< " " <<nextit->id<<endl;
							Nt++;
							//++it;
							//break;
							//cout << "Nt is" << Nt <<endl;
							//cout << "set prev_next " << it->id << " "<< previt->id<< " " <<nextit->id<<endl;
							//cout << "set prev_next " <<  previt->id<< " " <<nextit->id<<" "<< it->id <<endl;
							//cout << "set prev_next " <<  nextit->id<<" "<< it->id <<" "<< previt->id<<endl;

							++previt;
							++it;
							++nextit;
						}
					}

					++previt;
				}
			}
			++nextit;
		}
	}
	// it is done in two steps to avoid double counting triangles
	while (true)
	{

		//cout << (it->id)<<endl;
		if (it == g.he.end())
		{
			it = g.he.begin();
		}
		if (Nt == 80)
		{
			break;
		}
		//else { cout<< " running Nt is " << Nt<<endl;}
		int opindex = g.heidtoindex[it->opid];
		if ((it->nextid == -1 && it->previd == -1) && (g.he[opindex].nextid != -1 && g.he[opindex].previd != -1))
		{
			vector<HE>::iterator nextit = g.he.begin();
			while (true)
			{
				//cout << (nextit->id)<<endl;
				if (nextit == g.he.end())
				{
					break;
				}
				if (nextit->nextid == -1 && nextit->previd == -1)
				{
					vector<HE>::iterator previt = g.he.begin();
					while (true)
					{
						//cout << (previt->id)<<endl;
						if (previt == g.he.end())
						{
							break;
						}
						if (previt->nextid == -1 && previt->previd == -1)
						{
							if (it->vout == nextit->vin && nextit->vout == previt->vin && previt->vout == it->vin)
							{
								if (it->vin != nextit->vout && nextit->vin != previt->vout && previt->vin != it->vout)
								{
									g.set_prev_next(it->id, previt->id, nextit->id);
									g.set_prev_next(previt->id, nextit->id, it->id);
									g.set_prev_next(nextit->id, it->id, previt->id);
									//cout << "Nt is" << Nt <<endl;
									//cout << "set prev_next " << it->id << " "<< previt->id<< " " <<nextit->id<<endl;
									//cout << "set prev_next " <<  previt->id<< " " <<nextit->id<<" "<< it->id <<endl;
									//cout << "set prev_next " <<  nextit->id<<" "<< it->id <<" "<< previt->id<<endl;
									Nt++;
									//++it;
								}
							}
						}

						++previt;
					}
				}
				++nextit;
			}
		}
		++it;
	}
	/*for (vector<HE>::iterator it = g.he.begin() ; it != g.he.end(); it++) {
		cout << "EDGE  " <<distance(g.he.begin(),it) <<" id " << it->id << " vin " << g.vidtoindex[it->vin] << "vout " << g.vidtoindex[it->vout] <<endl;
		cout << "      opid " << it->opid << " nextid " << it->nextid << " previd " << it->previd <<endl;
		cout << "      hevec " << it->hevec[0] << " " << it->hevec[1]  << " "  << it->hevec[2] <<" l is " << it->l << endl;
		//cout << "      normal " << it->n[0] << " " << it->n[1] << " " << it->n[2] << " " <<endl <<endl;
	}
	cout << "Nt " << Nt <<endl;;*/
	//fprintf(stderr," edges : %d\n",g.Nhe);
	fclose(file);
	//exit(-1);
}

/* Read one bond line: "id type vin vout [holo]". The holo column was added
 * with the apo/holo model; older restart files omit it, so default to apo. */
static void read_bond_line(System &g, FILE *file)
{
	char line[256];
	int id, btype, vin, vout, holo = 0;
	while (fgets(line, sizeof(line), file))
	{
		int n = sscanf(line, "%d %d %d %d %d", &id, &btype, &vin, &vout, &holo);
		if (n <= 0)
			continue; // blank line
		if (n < 4)
		{
			cout << "ERROR reading bond line: " << line << endl;
			exit(-1);
		}
		if (n == 4)
			holo = 0;
		g.add_half_edge_type(vin - 1, vout - 1, btype - 1, -1);
		g.he[g.Nhe - 1].holo = (holo != 0);
		return;
	}
	cout << "ERROR: unexpected end of file while reading bonds" << endl;
	exit(-1);
}

/* this fuction should be updated with boundary index */
int read_restart_lammps_data_file(System &g, char filename[])
{

	int fNv = 0;
	int fNhe = 0;

	char s[100];
	char temp1[20], temp2[20], temp0[20];
	char TT[] = "Bonds";
	//char AA[] = "Atoms";
	char GG[] = "Angles";

	char II[] = "Impropers";

	FILE *file;
	if ((file = fopen(filename, "r")))
	{
		cout << "reading restart file" << endl;
		//int x = 0;
		int x = fscanf(file, "%*s %*s %s\n", temp0);
		int boundarysize = -1;
		if (x == 0)
		{
            std::cout << "error: cannot read reastart file" << std::endl;
			exit(-1);
		}
		int step = atoi(temp0);
		x = fscanf(file, "\n%d %*s", &fNv);			 //atoms
		x = fscanf(file, "\n%d %*s", &fNhe);		 //bonds
		x = fscanf(file, "\n%*s %*s");				 //angles next_ prev
		x = fscanf(file, "\n%*s %*s");				 //dihedrals
		x = fscanf(file, "\n%d %*s", &boundarysize); //impropers prev_boundary this next_boundary
		x = fscanf(file, "\n");
		x = fscanf(file, "\n%*s %*s %*s"); //vertex types
		x = fscanf(file, "\n%*s %*s %*s"); //bond types
		x = fscanf(file, "\n%*s %*s %*s"); //angle types
		x = fscanf(file, "\n%*s %*s %*s"); //improper types
		x = fscanf(file, "\n");
		x = fscanf(file, "\n%*s %*s %*s %*s");
		x = fscanf(file, "\n%*s %*s %*s %*s");
		x = fscanf(file, "\n%*s %*s %*s %*s");
		x = fscanf(file, "\n");
		x = fscanf(file, "\n%*s");
		x = fscanf(file, "\n");

		std::cout << "Num vertices: " << fNv << std::endl;

		double *vec = new double[3];
		for (int i = 0; i < fNv; i++)
		{

			x = fscanf(file, "%*d %*d %*d %*d %s %s %s\n", temp0, temp1, temp2);

			vec[0] = atof(temp0);
			vec[1] = atof(temp1);
			vec[2] = atof(temp2);
			fprintf(stderr,"%s %s %s\n", temp0,temp1,temp2);
			std::cout << "x y z readin: " << temp0 << " " << temp1 << " " << temp2 << std::endl;
			g.add_vertex(vec);
			//fprintf(stderr, "%d  %f %f %f \n",i, g.v[i].co[0],g.v[i].co[1],g.v[i].co[2]);
			std::cout << "x y z vertex: " << g.v[i].co[0] << " " << g.v[i].co[1] << " " << g.v[i].co[2] << std::endl;
		}
		delete[] vec;
		//fprintf(stdout, "read all Vertices\n graph has %d vertices", g.Nv);

		cout << "now edges" << endl;
		while (fscanf(file, "%s", s) == 1)
		{ //s[0]!='1') {
			if (strcmp(s, TT) == 0)
			{
				break;
			}
		}
		/* this part needs update for boundary edges with boundary index*/
		for (int i = 0; i < fNhe; i++)
		{
			read_bond_line(g, file);
			//fprintf(stderr, "add edge %d  %d %d %d\n",i,atoi(temp1)-1, atoi(temp2)-1,atoi(temp0)-1 );
			//cout << i <<endl;
		}

		cout << "now next previus from angles" << endl;
		while (fscanf(file, "%s", s) == 1)
		{ //s[0]!='1') {
			if (strcmp(s, GG) == 0)
			{
				break;
			}
		}
		for (int i = 0; i < fNhe; i++)
		{
			x = fscanf(file, "%*s %*s %s %s %s\n", temp0, temp1, temp2);
			g.set_prev_next(atoi(temp0) - 1, atoi(temp2) - 1, atoi(temp1) - 1);
		}

		cout << "now next previus boundary from impropers" << endl;
		while (fscanf(file, "%s", s) == 1)
		{ //s[0]!='1') {
			if (strcmp(s, II) == 0)
			{
				break;
			}
		}
		for (int i = 0; i < boundarysize; i++)
		{
			x = fscanf(file, "%*s %*s %s %s %s \n", temp0, temp1, temp2);
			g.he[atoi(temp0) - 1].boundary_index = atoi(temp2);
			g.he[atoi(temp1) - 1].boundary_index = atoi(temp2);
			g.set_prev_next_boundary(atoi(temp0) - 1, atoi(temp1) - 1);
			// this should get updated for double boundary
		}

		g.update_boundary();

		/*for (vector<HE>::iterator it = g.he.begin() ; it != g.he.end(); it++) {
			cout << "EDGE  " <<distance(g.he.begin(),it) <<" id " << it->id << " vin " << g.vidtoindex[it->vin] << "vout " << g.vidtoindex[it->vout] <<endl;
			cout << "      opid " << it->opid << " nextid " << it->nextid << " previd " << it->previd <<endl;
			cout << "      hevec " << it->hevec[0] << " " << it->hevec[1]  << " "  << it->hevec[2] <<" l is " << it->l << endl;
			//cout << "      normal " << it->n[0] << " " << it->n[1] << " " << it->n[2] << " " <<endl <<endl;
		}
		cout << "Nt " << Nt <<endl;;*/
		//fprintf(stderr," edges : %d\n",g.Nhe);
		fclose(file);
		return (step);
	}
	else
	{
		std::cout << "Warning: could not read initial data file. Making triangle instead." << std::endl;
		make_initial_triangle(g);

	}
	return (0);
}

/* this fuction should be updated with boundary index */
int read_restart_lammps_data_traj(System &g, FILE *trajfile, int step = -1)
{

	char s[100];
	char temp1[20], temp2[20], temp0[20];
	char TT[] = "Bonds";
	char GG[] = "Angles";
	char II[] = "Impropers";
	int initialstep = step;

	//initialstep=0 read trajectory and do analysis
	//initialstep=-1 only read trajectory
	//initailstep>0 read one fram and do analysis

	FILE *analysis_file;
	analysis_file = fopen("analysis.dat", "w");
	cout << "analysis file openned" << endl;
	
	if (trajfile)
	{
		cout << "reading restart file" << endl;
		;
		while (fscanf(trajfile, "%*s %*s %s\n", temp0) == 1)
		{
			std::cout << "test " << temp0 << std::endl;
			int x = 0;
			int fNv = -1;
			int fNhe = -1;
			int boundarysize = -1;
			step = atoi(temp0); //timestep -- sweep
			cout << "step " << step << endl;
			//x = fscanf(trajfile, "\n%*s", temp0);					 //atoms
			std::cout << temp0 << std::endl;
			x = fscanf(trajfile, "\n%*s");					 //atoms
			//if (x==0) break;

			x = fscanf(trajfile, "\n%*s");					 //bonds
			x = fscanf(trajfile, "\n%d %*s", &fNv);			 //atoms
			x = fscanf(trajfile, "\n%d %*s", &fNhe);		 //bonds
			x = fscanf(trajfile, "\n%*s %*s");				 //angles next_ prev
			x = fscanf(trajfile, "\n%d %*s", &boundarysize); //impropers prev_boundary this next_boundary
			x = fscanf(trajfile, "\n");
			x = fscanf(trajfile, "\n%*s %*s %*s"); //vertex
			x = fscanf(trajfile, "\n%*s %*s %*s");
			x = fscanf(trajfile, "\n%*s %*s %*s");
			x = fscanf(trajfile, "\n%*s %*s %*s"); //impropers
			x = fscanf(trajfile, "\n");
			x = fscanf(trajfile, "\n%*s %*s %*s %*s");
			x = fscanf(trajfile, "\n%*s %*s %*s %*s");
			x = fscanf(trajfile, "\n%*s %*s %*s %*s");
			x = fscanf(trajfile, "\n");
			x = fscanf(trajfile, "\n%*s");
			x = fscanf(trajfile, "\n");

			cout << " fNv is " << fNv << endl;
			cout << " fNhe is " << fNhe << endl;
			cout << "boundaysize is " << boundarysize << endl;
			double *vec = new double[3];
			for (int i = 0; i < fNv; i++)
			{

				x = fscanf(trajfile, "%*s %*s %s %s %s\n", temp0, temp1, temp2);

				vec[0] = atof(temp0);
				vec[1] = atof(temp1);
				vec[2] = atof(temp2);
				//fprintf(stderr,"%s %s %s %s %s\n" ,index,vtype ,temp0,temp1,temp2);
				g.add_vertex(vec);
				//fprintf(stderr, "%d  %f %f %f \n",i, g.v[i][0],g.v[i][1],g.v[i][2]);
			}
			delete[] vec;
			fprintf(stderr, "read all Vertices\n graph has %d vertices", g.Nv);

			//cout << "now edges" << endl;
			while (fscanf(trajfile, "%s", s) == 1)
			{ //s[0]!='1') {
				if (strcmp(s, TT) == 0)
				{
					break;
				}
			}
			/* this part needs update for boundary edges with boundary index*/
			cout << "fNhe is " << fNhe << endl;
			for (int i = 0; i < fNhe; i++)
			{
				read_bond_line(g, trajfile);
				fprintf(stderr, "add edge %d  %d %d %d\n", i, g.he[g.Nhe - 1].vin, g.he[g.Nhe - 1].vout, g.he[g.Nhe - 1].type);
				//cout << i <<endl;
			}

			cout << "now next previus from angles" << endl;
			while (fscanf(trajfile, "%s", s) == 1)
			{ //s[0]!='1') {
				if (strcmp(s, GG) == 0)
				{
					break;
				}
			}
			for (int i = 0; i < fNhe; i++)
			{
				x = fscanf(trajfile, "%*s %*s %s %s %s\n", temp0, temp1, temp2);
				g.set_prev_next(atoi(temp0) - 1, atoi(temp2) - 1, atoi(temp1) - 1);
			}

			cout << "now next previus boundary from impropers" << endl;
			while (fscanf(trajfile, "%s", s) == 1)
			{ //s[0]!='1') {
				if (strcmp(s, II) == 0)
				{
					break;
				}
			}
			cout << " here boundary size is" << boundarysize << endl;
			cout << g.he.size() << endl;
			for (int i = 0; i < boundarysize; i++)
			{
				x = fscanf(trajfile, "%*s %*s %s %s %s \n", temp0, temp1, temp2);
				cout << "read trajfile boundary index nest prev boundary" << endl;
				cout << "g.he[atoi(temp0) - 1].boundary_index=atoi(temp2);" << g.he[atoi(temp0) - 1].boundary_index << " = " << atoi(temp2) << endl;
				g.he[atoi(temp0) - 1].boundary_index = atoi(temp2);
				g.he[atoi(temp1) - 1].boundary_index = atoi(temp2);
				cout << "set next prev boundary" << endl;
				g.set_prev_next_boundary(atoi(temp0) - 1, atoi(temp1) - 1);
				// this should get updated for double boundary
			}

			cout << "update neigh" << endl;
			g.update_neigh();
			cout << "update normals" << endl;
			g.update_normals();

			if (initialstep == -1)
				break;

			cout << "now do analysis" << endl;

			dump_analysis(g, analysis_file, step, -1, -1);

			if (initialstep > 0)
				break;

			cout << "step" << step << endl;
			step++;
		}
		return (step);
	}
	
	fclose(analysis_file);
	return (0);
}


void recenter(System &g)
{
	//Set assembly center of mass to zero
	double XCM = 0;
	double YCM = 0;
	double ZCM = 0;
	for (vector<VTX>::iterator it = g.v.begin(); it != g.v.end(); ++it)
	{
		XCM += it->co[0];
		YCM += it->co[1];
		ZCM += it->co[2];
	}
	XCM /= g.Nv;
	YCM /= g.Nv;
	ZCM /= g.Nv;

	//cout << "HERE2"<<endl;
	double vx = XCM; //g.v[0].co[0];
	double vy = YCM; //g.v[0].co[1];
	double vz = ZCM; //g.v[0].co[2];
	for (vector<VTX>::iterator it = g.v.begin(); it != g.v.end(); ++it)
	{
		it->co[0] -= vx;
		it->co[1] -= vy;
		it->co[2] -= vz;
	}
	g.update_boundary();
}

int surfclosev(System &g)
{
	int alln = 0;
	for (vector<VTX>::iterator it = g.v.begin(); it != g.v.end(); ++it)
	{
		alln += it->vneigh.size();
		if (it->vneigh.size() > 0)
		{
			//cout<< "vindex is " << distance(g.v.begin(),it) <<  " vid is" << it->vid ;
			for (vector<int>::iterator itv = it->vneigh.begin(); itv != it->vneigh.end(); itv++)
			{

				//cout <<"     neighbors are " << *itv << " vindex is " << g.vidtoindex[*itv] ;
				if (g.vidtoindex[*itv] == -1)
				{
					cout << "wrong neighbor" << endl;
					exit(-1);
				}
			}
			//cout<<endl;
		}
	}

	if (alln % 2 != 0)
	{
		cout << " odd neighbors" << endl;
		exit(-1);
	}

	int surfclosevCount = 0;
	for (vector<int>::iterator it = g.boundaryv.begin(); it != g.boundaryv.end(); ++it)
	{
		if (g.v[g.vidtoindex[*it]].vneigh.size() > 0)
		{
			for (vector<int>::iterator itv = g.v[g.vidtoindex[*it]].vneigh.begin(); itv != g.v[g.vidtoindex[*it]].vneigh.end(); itv++)
			{
				if (veclen(g.v[g.vidtoindex[*itv]].co, g.v[g.vidtoindex[*it]].co) < .5 * g.l0[0])
				{
					surfclosevCount += 1;
					break;
				}
			}
		}
	}
	return (surfclosevCount);
}
//void show_status(System &g, int frame, int sweep, int seconds ){

void make_initial_triangle(System &g)
{
	double xyz0[3];
	xyz0[0] = 0;
	xyz0[1] = 0;
	xyz0[2] = 0;

	for (int i = 0; i < 3; i++)
	{
		g.add_vertex(xyz0);
		xyz0[0] = cos(i * M_PI / 3);
		xyz0[1] = sin(i * M_PI / 3);
		xyz0[2] = 0;
	}
	//for (int i=0; i<3; i++) {

	//	int j=i+1;
	//	if (i==2) { j=0;}
	//	if (i>=Nvlast || j>=Nvlast) { cout << "ERROR in make triangle" << endl; exit(-1); }
	g.add_half_edge_type(g.v[0].vid, g.v[1].vid, 2, -1);
	g.add_half_edge_type(g.v[1].vid, g.v[0].vid, 1, 0); //boundary
	g.add_half_edge_type(g.v[1].vid, g.v[2].vid, 0, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[1].vid, 3, 0); //boundary
	g.add_half_edge_type(g.v[2].vid, g.v[0].vid, 1, -1);
	g.add_half_edge_type(g.v[0].vid, g.v[2].vid, 2, 0); //boundary

	g.set_prev_next(g.he[0].id, g.he[4].id, g.he[2].id);
	g.set_prev_next(g.he[2].id, g.he[0].id, g.he[4].id);
	g.set_prev_next(g.he[4].id, g.he[2].id, g.he[0].id);

	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	g.update_boundary();
	std:: cout << "AFTER update_boundary:" << std::endl;
	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	//exit(1);
}

void make_initial_pentamer(System &g)
{
	double xyz0[3];
	xyz0[0] = 0;
	xyz0[1] = 0;
	xyz0[2] = 0;

	for (int i = 0; i < 3; i++)
	{
		g.add_vertex(xyz0);
		xyz0[0] = cos(i * M_PI / 3);
		xyz0[1] = sin(i * M_PI / 3);
		xyz0[2] = 0;
	}
	//for (int i=0; i<3; i++) {

	//	int j=i+1;
	//	if (i==2) { j=0;}
	//	if (i>=Nvlast || j>=Nvlast) { cout << "ERROR in make pentamer" << endl; exit(-1); }
	g.add_half_edge_type(g.v[0].vid, g.v[1].vid, 2, -1);
	g.add_half_edge_type(g.v[1].vid, g.v[0].vid, 1, 0); //boundary
	g.add_half_edge_type(g.v[1].vid, g.v[2].vid, 0, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[1].vid, 3, 0); //boundary
	g.add_half_edge_type(g.v[2].vid, g.v[0].vid, 1, -1);
	g.add_half_edge_type(g.v[0].vid, g.v[2].vid, 2, 0); //boundary

	g.set_prev_next(g.he[0].id, g.he[4].id, g.he[2].id);
	g.set_prev_next(g.he[2].id, g.he[0].id, g.he[4].id);
	g.set_prev_next(g.he[4].id, g.he[2].id, g.he[0].id);

	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make pentame updating edge" << it->id << endl;
		;
		g.update_half_edge(it->id);
		cout << it->id << "in make pentamer  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
	}

	g.update_boundary();
	//exit(-1);

	cout << " HEREH in pentamer 2" << endl;
	double *vco = new double[3];

	for (int x = 0; x < 3; x++)
	{
		g.update_boundary();
		//dump_lammps_data_file(g, frame++);

		cout << " after g.update boundary" << endl;
		g.new_vertex(g.Nhe - 1, vco);
		cout << vco[0] << " " << vco[1] << " " << vco[2] << endl;
		//exit(-1);
		g.force_add_dimer(g.Nhe - 1, vco, 0, 1);
		g.update_half_edge(g.Nhelast - 1);
		g.update_half_edge(g.Nhelast - 2);
		g.update_half_edge(g.Nhelast - 3);
		g.update_half_edge(g.Nhelast - 4);
	}
	//exit(-1);
	g.update_boundary();
	g.force_add_monomer(1, g.Nhe - 1, 0);
	g.update_half_edge(g.Nhelast - 1);
	g.update_half_edge(g.Nhelast - 2);

	delete[] vco;
	//exit(-1);
	//int vind=-1;
	g.update_boundary();
}

void make_initial_diamond_AB(System &g)
{
	//Create vertices
	double xyz0[3];
	xyz0[0] = 0;
	xyz0[1] = 0;
	xyz0[2] = 0;

	for (int i = 0; i < 3; i++)
	{
		g.add_vertex(xyz0);
		xyz0[0] = cos(i * M_PI / 3);
		xyz0[1] = sin(i * M_PI / 3);
		xyz0[2] = 0;
	}
	//Last vertex creates a diamond
	xyz0[0] = 0;
	xyz0[1] = 2*sin(M_PI/3);
	xyz0[2] = 0;
	g.add_vertex(xyz0);

	//Here, the first two arguments are the vertex indices
	//The third argument is the dimer type (0=CD,1=BA,2=AB,3=DC)
	//The last argument says whether this half edge is on the boundary or not
	//First AB
	g.add_half_edge_type(g.v[0].vid, g.v[1].vid, 1, -1); 
	g.add_half_edge_type(g.v[1].vid, g.v[0].vid, 2, 0); //boundary
	//Middle AB
	g.add_half_edge_type(g.v[1].vid, g.v[2].vid, 2, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[1].vid, 1, -1);
	//Top right CD
	g.add_half_edge_type(g.v[2].vid, g.v[0].vid, 0, -1);
	g.add_half_edge_type(g.v[0].vid, g.v[2].vid, 3, 0); //boundary
	//Bottom right CD
	g.add_half_edge_type(g.v[1].vid, g.v[3].vid, 2, -1);
	g.add_half_edge_type(g.v[3].vid, g.v[1].vid, 1, 0); //boundary
	//Bottom left AB
	g.add_half_edge_type(g.v[3].vid, g.v[2].vid, 0, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[3].vid, 3, 0); //boundary

	//Set indices determining half edge connectivity
	//TODO: update comments below to reflect correct connectivity
	g.set_prev_next(g.he[0].id, g.he[4].id, g.he[2].id); //BA-AB-CD
	g.set_prev_next(g.he[2].id, g.he[0].id, g.he[4].id); //AB-CD-BA
	g.set_prev_next(g.he[4].id, g.he[2].id, g.he[0].id); //CD-BA-AB
	g.set_prev_next(g.he[6].id, g.he[3].id, g.he[8].id); //CD-CD-CD
	g.set_prev_next(g.he[8].id, g.he[6].id, g.he[3].id); //CD-CD-CD
	g.set_prev_next(g.he[3].id, g.he[8].id, g.he[6].id); //CD-CD-CD

	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	g.update_boundary();
	std:: cout << "AFTER update_boundary:" << std::endl;
	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	//exit(1);
}

void make_initial_diamond_CD(System &g)
{
	//Create vertices
	double xyz0[3];
	xyz0[0] = 0;
	xyz0[1] = 0;
	xyz0[2] = 0;

	for (int i = 0; i < 3; i++)
	{
		g.add_vertex(xyz0);
		xyz0[0] = cos(i * M_PI / 3);
		xyz0[1] = sin(i * M_PI / 3);
		xyz0[2] = 0;
	}
	//Last vertex creates a diamond
	xyz0[0] = 0;
	xyz0[1] = 2*sin(M_PI/3);
	xyz0[2] = 0;
	g.add_vertex(xyz0);

	//Here, the first two arguments are the vertex indices
	//The third argument is the dimer type (0=CD,1=BA,2=AB,3=DC)
	//The last argument says whether this half edge is on the boundary or not
	//First AB
	g.add_half_edge_type(g.v[0].vid, g.v[1].vid, 2, -1); 
	g.add_half_edge_type(g.v[1].vid, g.v[0].vid, 1, 0); //boundary
	//Middle CD
	g.add_half_edge_type(g.v[1].vid, g.v[2].vid, 0, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[1].vid, 3, -1);
	//Second AB
	g.add_half_edge_type(g.v[2].vid, g.v[0].vid, 1, -1);
	g.add_half_edge_type(g.v[0].vid, g.v[2].vid, 2, 0); //boundary
	//Second CD
	g.add_half_edge_type(g.v[1].vid, g.v[3].vid, 3, -1);
	g.add_half_edge_type(g.v[3].vid, g.v[1].vid, 0, 0); //boundary
	//Third CD
	g.add_half_edge_type(g.v[3].vid, g.v[2].vid, 3, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[3].vid, 0, 0); //boundary

	//Set indices determining half edge connectivity
	g.set_prev_next(g.he[0].id, g.he[4].id, g.he[2].id); //BA-AB-CD
	g.set_prev_next(g.he[2].id, g.he[0].id, g.he[4].id); //AB-CD-BA
	g.set_prev_next(g.he[4].id, g.he[2].id, g.he[0].id); //CD-BA-AB
	g.set_prev_next(g.he[6].id, g.he[3].id, g.he[8].id); //CD-CD-CD
	g.set_prev_next(g.he[8].id, g.he[6].id, g.he[3].id); //CD-CD-CD
	g.set_prev_next(g.he[3].id, g.he[8].id, g.he[6].id); //CD-CD-CD

	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	g.update_boundary();
	std:: cout << "AFTER update_boundary:" << std::endl;
	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	//exit(1);
}

void make_initial_diamond_DC(System &g)
{
	//Create vertices
	double xyz0[3];
	xyz0[0] = 0;
	xyz0[1] = 0;
	xyz0[2] = 0;

	for (int i = 0; i < 3; i++)
	{
		g.add_vertex(xyz0);
		xyz0[0] = cos(i * M_PI / 3);
		xyz0[1] = sin(i * M_PI / 3);
		xyz0[2] = 0;
	}
	//Last vertex creates a diamond
	xyz0[0] = 0;
	xyz0[1] = 2*sin(M_PI/3);
	xyz0[2] = 0;
	g.add_vertex(xyz0);

	//Here, the first two arguments are the vertex indices
	//The third argument is the dimer type (0=CD,1=BA,2=AB,3=DC)
	//The last argument says whether this half edge is on the boundary or not
	//First AB
	g.add_half_edge_type(g.v[0].vid, g.v[1].vid, 0, -1); 
	g.add_half_edge_type(g.v[1].vid, g.v[0].vid, 3, 0); //boundary
	//Middle CD
	g.add_half_edge_type(g.v[1].vid, g.v[2].vid, 0, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[1].vid, 3, -1);
	//Second AB
	g.add_half_edge_type(g.v[2].vid, g.v[0].vid, 0, -1);
	g.add_half_edge_type(g.v[0].vid, g.v[2].vid, 3, 0); //boundary
	//Second CD
	g.add_half_edge_type(g.v[1].vid, g.v[3].vid, 3, -1);
	g.add_half_edge_type(g.v[3].vid, g.v[1].vid, 0, 0); //boundary
	//Third CD
	g.add_half_edge_type(g.v[3].vid, g.v[2].vid, 3, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[3].vid, 0, 0); //boundary

	//Set indices determining half edge connectivity
	g.set_prev_next(g.he[0].id, g.he[4].id, g.he[2].id); //CD-CD-CD
	g.set_prev_next(g.he[2].id, g.he[0].id, g.he[4].id); //CD-CD-CD
	g.set_prev_next(g.he[4].id, g.he[2].id, g.he[0].id); //CD-BA-AB
	g.set_prev_next(g.he[6].id, g.he[3].id, g.he[8].id); //CD-CD-CD
	g.set_prev_next(g.he[8].id, g.he[6].id, g.he[3].id); //CD-CD-CD
	g.set_prev_next(g.he[3].id, g.he[8].id, g.he[6].id); //CD-CD-CD

	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	g.update_boundary();
	std:: cout << "AFTER update_boundary:" << std::endl;
	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	//exit(1);	
}

void make_initial_diamond_sheet_all_sites_filled(System &g)
{
	//Create vertices
	double xyz0[3];
	xyz0[0] = 0;
	xyz0[1] = 0;
	xyz0[2] = 0;
	g.add_vertex(xyz0);

	for (int i = 1; i < 3; i++)
	{
		xyz0[0] = cos(i * M_PI / 3);
		xyz0[1] = sin(i * M_PI / 3);
		xyz0[2] = 0;
    	g.add_vertex(xyz0);
	}
	//Last vertex creates a diamond
	xyz0[0] = 0;
	xyz0[1] = 2*sin(M_PI/3);
	xyz0[2] = 0;
	g.add_vertex(xyz0);

	//Here, the first two arguments are the vertex indices
	//The third argument is the dimer type (0=CD,1=BA,2=AB,3=DC)
	//The last argument says whether this half edge is on the boundary or not
	//First CD
	g.add_half_edge_type(g.v[0].vid, g.v[1].vid, 0, -1); 
	g.add_half_edge_type(g.v[1].vid, g.v[0].vid, 3, 0); //boundary
	//Middle CD
	g.add_half_edge_type(g.v[1].vid, g.v[2].vid, 0, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[1].vid, 3, -1);
	//Second CD
	g.add_half_edge_type(g.v[2].vid, g.v[0].vid, 0, -1);
	g.add_half_edge_type(g.v[0].vid, g.v[2].vid, 3, 0); //boundary
	//Second CD
	g.add_half_edge_type(g.v[1].vid, g.v[3].vid, 3, -1);
	g.add_half_edge_type(g.v[3].vid, g.v[1].vid, 0, 0); //boundary
	//Third CD
	g.add_half_edge_type(g.v[3].vid, g.v[2].vid, 3, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[3].vid, 0, 0); //boundary

	//Set indices determining half edge connectivity
	g.set_prev_next(g.he[0].id, g.he[4].id, g.he[2].id); //CD-CD-CD
	g.set_prev_next(g.he[2].id, g.he[0].id, g.he[4].id); //CD-CD-CD
	g.set_prev_next(g.he[4].id, g.he[2].id, g.he[0].id); //CD-CD-CD
	g.set_prev_next(g.he[6].id, g.he[3].id, g.he[8].id); //CD-CD-CD
	g.set_prev_next(g.he[8].id, g.he[6].id, g.he[3].id); //CD-CD-CD
	g.set_prev_next(g.he[3].id, g.he[8].id, g.he[6].id); //CD-CD-CD

	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	g.update_boundary();
	std:: cout << "AFTER update_boundary:" << std::endl;
	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}

    //Add drugs
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++){
    
        if (!(g.is_boundary(it->id) > 0)){
            it->din = 1;
            g.Nd++;
            std::cout << "test: " << it->din << std::endl;
        }
        g.update_half_edge(it->id);
    }
	//exit(1);	
}

void make_initial_diamond_sheet_all_sites_filled_but_one(System &g)
{
	//Create vertices
	double xyz0[3];
	xyz0[0] = 0;
	xyz0[1] = 0;
	xyz0[2] = 0;
	g.add_vertex(xyz0);

	for (int i = 1; i < 3; i++)
	{
		xyz0[0] = cos(i * M_PI / 3);
		xyz0[1] = sin(i * M_PI / 3);
		xyz0[2] = 0;
    	g.add_vertex(xyz0);
	}
	//Last vertex creates a diamond
	xyz0[0] = 0;
	xyz0[1] = 2*sin(M_PI/3);
	xyz0[2] = 0;
	g.add_vertex(xyz0);

	//Here, the first two arguments are the vertex indices
	//The third argument is the dimer type (0=CD,1=BA,2=AB,3=DC)
	//The last argument says whether this half edge is on the boundary or not
	//First CD
	g.add_half_edge_type(g.v[0].vid, g.v[1].vid, 0, -1); 
	g.add_half_edge_type(g.v[1].vid, g.v[0].vid, 3, 0); //boundary
	//Middle CD
	g.add_half_edge_type(g.v[1].vid, g.v[2].vid, 0, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[1].vid, 3, -1);
	//Second CD
	g.add_half_edge_type(g.v[2].vid, g.v[0].vid, 0, -1);
	g.add_half_edge_type(g.v[0].vid, g.v[2].vid, 3, 0); //boundary
	//Second CD
	g.add_half_edge_type(g.v[1].vid, g.v[3].vid, 3, -1);
	g.add_half_edge_type(g.v[3].vid, g.v[1].vid, 0, 0); //boundary
	//Third CD
	g.add_half_edge_type(g.v[3].vid, g.v[2].vid, 3, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[3].vid, 0, 0); //boundary

	//Set indices determining half edge connectivity
	g.set_prev_next(g.he[0].id, g.he[4].id, g.he[2].id); //CD-CD-CD
	g.set_prev_next(g.he[2].id, g.he[0].id, g.he[4].id); //CD-CD-CD
	g.set_prev_next(g.he[4].id, g.he[2].id, g.he[0].id); //CD-CD-CD
	g.set_prev_next(g.he[6].id, g.he[3].id, g.he[8].id); //CD-CD-CD
	g.set_prev_next(g.he[8].id, g.he[6].id, g.he[3].id); //CD-CD-CD
	g.set_prev_next(g.he[3].id, g.he[8].id, g.he[6].id); //CD-CD-CD

	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	g.update_boundary();
	std:: cout << "AFTER update_boundary:" << std::endl;
	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}

    //Add drugs
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++){
    
        if (!(g.is_boundary(it->id) > 0)){
            if(it->id!=4){
                it->din = 1;
                g.Nd++;
            }
            std::cout << "test: " << it->din << std::endl;
        }
        g.update_half_edge(it->id);
    }
	//exit(1);	
}

void make_initial_7mer(System &g)
{
    g.Nd=0;
	//Create vertices
	//1st 
	double xyz0[3];
	xyz0[0] = 0;
	xyz0[1] = 0;
	xyz0[2] = 0;
	g.add_vertex(xyz0);

    //2nd
    xyz0[0] = 1;
    xyz0[1] = 0;
    xyz0[2] = 0;
	g.add_vertex(xyz0);

    //3rd
    xyz0[0] = 0.5;
    xyz0[1] = sin(M_PI/3);
    xyz0[2] = 0;
    g.add_vertex(xyz0);

    //4th
    xyz0[0] = 2;
    xyz0[1] = 0;
    xyz0[2] = 0;
	g.add_vertex(xyz0);

    //5th
    xyz0[0] = 1.5;
    xyz0[1] = sin(M_PI/3);
    xyz0[2] = 0;
    g.add_vertex(xyz0);

	//Here, the first two arguments are the vertex indices
	//The third argument is the dimer type (0=CD,1=BA,2=AB,3=DC)
	//The last argument says whether this half edge is on the boundary or not
	//First CD
	g.add_half_edge_type(g.v[0].vid, g.v[1].vid, 0, -1); 
	g.add_half_edge_type(g.v[1].vid, g.v[0].vid, 3, 0); //boundary
	//2nd CD
	g.add_half_edge_type(g.v[1].vid, g.v[2].vid, 0, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[1].vid, 3, -1);
	//3rd CD
	g.add_half_edge_type(g.v[2].vid, g.v[0].vid, 0, -1);
	g.add_half_edge_type(g.v[0].vid, g.v[2].vid, 3, 0); //boundary
	//4th CD
	g.add_half_edge_type(g.v[1].vid, g.v[3].vid, 0, -1);
	g.add_half_edge_type(g.v[3].vid, g.v[1].vid, 3, 0); //boundary
	//5th CD
	g.add_half_edge_type(g.v[3].vid, g.v[4].vid, 0, -1);
	g.add_half_edge_type(g.v[4].vid, g.v[3].vid, 3, 0); //boundary
	//6th CD
	g.add_half_edge_type(g.v[4].vid, g.v[1].vid, 0, -1);
	g.add_half_edge_type(g.v[1].vid, g.v[4].vid, 3, -1); 
	//7th CD
	g.add_half_edge_type(g.v[4].vid, g.v[2].vid, 3, -1);
	g.add_half_edge_type(g.v[2].vid, g.v[4].vid, 0, 0); //boundary

	//Set indices determining half edge connectivity
	g.set_prev_next(g.he[0].id, g.he[4].id, g.he[2].id); //CD-CD-CD
	g.set_prev_next(g.he[2].id, g.he[0].id, g.he[4].id); //CD-CD-CD
	g.set_prev_next(g.he[4].id, g.he[2].id, g.he[0].id); //CD-CD-CD
	g.set_prev_next(g.he[6].id, g.he[10].id, g.he[8].id); //CD-CD-CD
	g.set_prev_next(g.he[10].id, g.he[8].id, g.he[6].id); //CD-CD-CD
	g.set_prev_next(g.he[8].id, g.he[6].id, g.he[10].id); //CD-CD-CD
    g.set_prev_next(g.he[12].id, g.he[11].id, g.he[3].id);
    g.set_prev_next(g.he[11].id, g.he[3].id, g.he[12].id);
    g.set_prev_next(g.he[3].id, g.he[12].id, g.he[11].id);

	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}
	g.update_boundary();
	std:: cout << "AFTER update_boundary:" << std::endl;
	for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++)
	{
		cout << "in make triangle updating edge" << it->id << endl;

		g.update_half_edge(it->id);
		cout << it->id << "in make triangle  TYPE " << g.he[it->id].type << " opid " << it->opid << " OP TYPE " << g.he[g.heidtoindex[it->opid]].type << endl;
		cout << it->id << "in make triangle  ID " << it->id << " nextid " << it->nextid << " previd " << it->previd << endl;
		cout << it->id << "in make triangle  boundary Index " << it->boundary_index << " next_boundary " << it->nextid_boundary << " previd boundary " << it->previd_boundary << endl;
	}

    //Add drugs
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++){
    
        if (!(g.is_boundary(it->id) > 0)){
            it->din = 1;
            g.Nd++;
            std::cout << g.Nd << std::endl;
            std::cout << "test: " << it->din << std::endl;
        }
        g.update_half_edge(it->id);
    }
    std::cout << "num CAMs added: " << g.Nd << std::endl;
    for (vector<HE>::iterator it = g.he.begin(); it != g.he.end(); it++){
        std::cout << it->din << std::endl;
    }
	//exit(1);	
}

void make_initial_from_file(System &g, std::string filename)
{
	std::ifstream file(filename);
	file.exceptions(std::ifstream::failbit);
	try
	{
		//Read line-by-line
		std::string line;
		int cnt = 0;

		//Skip headers
		std::getline(file,line);
		std::getline(file,line);

		//Get number of atoms
		int fNv = 0;
		while(std::getline(file,line))
		{
			line.erase(std::remove_if(line.begin(), line.end(), ::isspace), line.end()); //remove whitespace
			cnt++;
		}
	}
	catch (std::ifstream::failure &e)
    {
        if (!file.eof()) std::cerr << "Exception opening/reading/closing in file\n";
    }

}

void System::set_obs(Observer &anObs) {

    obs = &anObs;
}

Observer System::get_obs() {

    if (obs) {
        return *obs;
    }
    else {
        throw("Error: no observer set!");
    }
}

double System::get_order_parameter() {
    
    if (order_parameter=="single_particle_x") {
        return 0;//g.particles[0].pos(0);
    }
    else{
        std::cout << "Error: order parameter not yet implemented!" << std::endl;
        exit(-1);
    }
}
