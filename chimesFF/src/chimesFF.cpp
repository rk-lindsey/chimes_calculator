/* 
    ChIMES Calculator
    Copyright (C) 2020 Rebecca K. Lindsey, Nir Goldman, and Laurence E. Fried
    Contributing Author:  Rebecca K. Lindsey (2020) 
*/

#include<array>
#include<vector>
#include<iostream>
#include<iomanip>
#include<fstream>
#include<string>
#include<sstream>
#include<cstdlib>
#include<algorithm>
#include<cmath>
#include<map>
#include<tuple>

using namespace std;

#include "chimesFF.h"    

template <typename T>
int get_index(const vector<T>  & vec, const T  & element)
{
    auto it = find(vec.begin(), vec.end(), element);
 
    if (it != vec.end())
    {
        return distance(vec.begin(), it);
    }
    else
    {
        cout << "chimesFF: " << "ERROR: Could not find element in vector" << endl;
        exit(0);
    }
}

template <typename T>
int get_index_if(const vector<T>  & vec, const T  & element, vector<bool> & disqualified)
{

    if (disqualified.size() != vec.size())
    {
        cout << "chimesFF: " << "ERROR: get_index_if(...): Qualification criteria does not match vector length" << endl;
        cout << "chimesFF: " << "vec.size(): " << vec.size() << endl;
        cout << "chimesFF: " << "disqualified.size(): " << disqualified.size() << endl;
        exit(0);
    }

    for(int i=0; i<vec.size(); i++)
    {
        if ((vec[i]==element) && (!disqualified[i]))
        {
            disqualified[i] = true;
            return i;
        }
    }

    cout << "chimesFF: " << "ERROR: Could not find element in vector: " << element << endl;
    
    for(int i=0; i<vec.size(); i++)
        cout << "chimesFF: " << "\t" << vec[i] << " " << disqualified[i] << endl;
    
    exit(0);
}

int chimesFF::get_proper_pair(string ty1, string ty2)
{

    for(int i=0; i<pair_params_atm_chem_1.size(); i++)
    {
        if (ty1 == pair_params_atm_chem_1[i])
            if (ty2 == pair_params_atm_chem_2[i])
                return i;
        
        if (ty2 == pair_params_atm_chem_1[i])
            if (ty1 == pair_params_atm_chem_2[i])
                return i;
    }
            
    cout << "chimesFF: " << "ERROR: No proper pair name found for atom types" << ty1 << ", " << ty2 << endl;
    exit(0);
}

string get_directory_path(const string& file_path) 
{
    size_t pos = file_path.find_last_of("/\\");
    
    if (pos != string::npos) 
        return file_path.substr(0, pos);
    else 
        return ""; // If no directory path is available
}

static string join_path_chimes(const string &dir, const string &file)
{
    if (dir.empty())
        return file;

    if (dir.back() == '/' || dir.back() == '\\')
        return dir + file;

    return dir + "/" + file;
}

chimesFF::chimesFF()
{
    natmtyps = 0;
    penalty_params.resize(2);
    
    // Set defaults
    
#ifdef TABULATION
    tabulate_2B = false;
    tabulate_3B = false;
    tabulate_4B_svd3x3 = false;
    tabulate_4B_svd4x2 = false;
    tabulate_4B_cp = false;
#endif
    
    fcut_type = fcutType::CUBIC ;
    
    penalty_params[0] = 0.01;
    penalty_params[1] = 1.0E4;

    inner_smooth_distance = 0.01 ;
	
}
chimesFF::~chimesFF(){}

void chimesFF::init(int mpi_rank)
{
    rank = mpi_rank;
    print_pretty_stuff();
}

void chimesFF::print_pretty_stuff()
{
    if (rank == 0)
    {
        cout << "chimesFF: " <<  endl;
        cout << "chimesFF: " << "01000011011010001001001010011010100010101010011 0100010101101110110011101101001011011101100101  " << endl;
        cout << "chimesFF: " <<  endl;
        cout << "chimesFF: " << "      _____  _      _____  __  __  ______   _____   ______                _                      " << endl;
        cout << "chimesFF: " << "     / ____|| |    |_   _||  \\/  ||  ____| / ____| |  ____|              (_)                    " << endl;
        cout << "chimesFF: " << "    | |     | |__    | |  | \\  / || |__   | (___   | |__    _ __    __ _  _  _ __    ___        " << endl;
        cout << "chimesFF: " << "    | |     | '_ \\   | |  | |\\/| ||  __|   \\___ \\  |  __|  | '_ \\  / _` || || '_ \\  / _ \\ " << endl;
        cout << "chimesFF: " << "    | |____ | | | | _| |_ | |  | || |____  ____) | | |____ | | | || (_| || || | | ||  __/        " << endl;
        cout << "chimesFF: " << "     \\_____||_| |_||_____||_|  |_||______||_____/  |______||_| |_| \\__, ||_||_| |_| \\___|     " << endl;
        cout << "chimesFF: " << "                                                                    __/ |                        " << endl;
        cout << "chimesFF: " << "                                                                   |___/                         " << endl;  
        cout << "chimesFF: " << endl;
        cout << "chimesFF: " << "                     Copyright (C) 2020 R.K. Lindsey, L.E. Fried, N. Goldman                     " << endl;    
        cout << "chimesFF: " << endl;
        cout << "chimesFF: " << "01000011011010001001001010011010100010101010011 0100010101101110110011101101001011011101100101   " << endl;
        cout << "chimesFF: " << endl;
    }
      
}

int chimesFF::split_line(string line, vector<string> & items)
{
    // Break a line up into tokens based on space separators.
    // Returns the number of tokens parsed.
    
    string       contents;
    stringstream sstream;

    // Strip comments beginining with ! or ## and terminal new line

    int pos = line.find('!');
      
    if ( pos != string::npos ) 
        line.erase(pos, line.length() - pos);

    pos = line.find("##");
    if ( pos != string::npos ) 
        line.erase(pos, line.length()-pos);

    pos = line.find('\n');
    if ( pos != string::npos ) 
        line.erase(pos, 1);

    sstream.str(line);
     
    items.clear();

    while ( sstream >> contents ) 
        items.push_back(contents);

    return items.size();
}

string chimesFF::get_next_line(istream& str)
{
    // Read a line and return it, with error checking.
    
    string line;

    getline(str, line);
    
    if ( ! str.good() )
    {
        if (rank == 0)
            cout << "chimesFF: " << "Error reading line" << line << endl;
        exit(0);
    } 

    return line;
}

#ifdef TABULATION
void chimesFF::read_2B_tab(string tab_file, bool energy)
{
    // Note: Force and energy tabulation should use the same exact rij values
    // Note: Those rij values should be listed in ascending order
    
    ifstream tab_files;
    
    if (energy)
        tab_file += ".energy";
    else
        tab_file += ".force";
    tab_files.open(tab_file);
    
    
    if (!tab_files.is_open())
    {
        cout << "ERROR: Could not open file: " << tab_file << endl;
        exit(0);
    }

    // Tabulated file format:
    // nlines of tabulated data to follow
    // nlines rows of rij energy/force

    vector<double> tmp_rij;
    vector<double> tmp_val;
    int ntablines = stoi(get_next_line(tab_files));
    
    string line;
    vector<string> tmp_str_items;
    int tmp_no_items;

    for (int i=0; i<ntablines; i++)
    {
        line         = get_next_line(tab_files);
        tmp_no_items = split_line(line, tmp_str_items);
    
        if (tmp_no_items != 2)
        {
            cout << "ERROR: Expected to read two items distance and a force or energy, instead read " << tmp_no_items << " items" << endl;
            cout << "       Line: " << line << endl;
            exit(0);
        }

        tmp_rij.push_back(stod(tmp_str_items[0]));
        tmp_val.push_back(stod(tmp_str_items[1]));
    }

    if (energy)
    {
        tab_r.push_back(tmp_rij);
        tab_e.push_back(tmp_val);                        
    }
    else
        tab_f.push_back(tmp_val);   
    
    tab_files.close();
}

void chimesFF::read_3B_tab(string tab_file, bool energy)
{
    // Note: Force and energy tabulation should use the same exact rij values
    // Note: Those rij values should be listed in ascending order
    // Note: Pairs should be sorted alphabetically, i.e., CC CO CO versus CO CC CO or CO CO CC
    // Note: For pairs of the same type, the data should be sorted such that the first column alway has the larger number... this symmetry will lead to smaller tabulation file sizes
    
    ifstream tab_files;
    
    if (energy)
        tab_file += ".energy";
    else
        tab_file += ".force";
    
    tab_files.open(tab_file);
    
    if (!tab_files.is_open())
    {
        cout << "ERROR: Could not open file: " << tab_file << endl;
        exit(0);
    }

    // Tabulated file format:
    // nlines of tabulated data to follow
    // Energy: nlines rows of rij rik rjk energy
    // Force:  nlines rows of rij rik rjk fscalar_ij fscalar_ik fscalar_jk

    vector<double> tmp_rij;
    vector<double> tmp_rik;
    vector<double> tmp_rjk;
    
    vector<double> tmp_val_ij;
    vector<double> tmp_val_ik;
    vector<double> tmp_val_jk;
    
    
    int ntablines = stoi(get_next_line(tab_files));
    
    string line;
    vector<string> tmp_str_items;
    int tmp_no_items;

    for (int i=0; i<ntablines; i++)
    {
        line         = get_next_line(tab_files);
        tmp_no_items = split_line(line, tmp_str_items);

        if ((tmp_no_items != 4) && (tmp_no_items != 6))
        {
            cout << "ERROR: Expected to read either: " << endl;
            cout << "1. rij rik rjk energy" << endl;
            cout << "2. rij rik rjk fscalar_ij fscalar_ik fscalar_jk" << endl;
            cout <<"Instead, read " << tmp_no_items << " items" << endl;
            cout << "       Line: " << line << endl;
            exit(0);
        }
        
        //==cout << tmp_str_items[0] << " " << tmp_str_items[1] << endl;
    
        tmp_rij.push_back(stod(tmp_str_items[0]));
        tmp_rik.push_back(stod(tmp_str_items[1]));
        tmp_rjk.push_back(stod(tmp_str_items[2]));
        if (tmp_no_items == 4)
        {
            tmp_val_ij.push_back(stod(tmp_str_items[3]));
        }
        else
        {
            tmp_val_ij.push_back(stod(tmp_str_items[3]));
            tmp_val_ik.push_back(stod(tmp_str_items[4]));
            tmp_val_jk.push_back(stod(tmp_str_items[5]));
        }
       // cout << tmp_str_items[3] << endl;
    }

    if (energy)
    {
        tab_rij_3B.push_back(tmp_rij);
        tab_rik_3B.push_back(tmp_rik);
        tab_rjk_3B.push_back(tmp_rjk);
        tab_e_3B.push_back(tmp_val_ij);                     
    }
    else
    {
       // for (int i=0; i<tmp_val_ij.size(); i++){cout << tmp_val_ij[i]<< endl;}

        tab_f_ij_3B.push_back(tmp_val_ij); 
        tab_f_ik_3B.push_back(tmp_val_ik); 
        tab_f_jk_3B.push_back(tmp_val_jk); 
    }

    tab_files.close();
}
#endif

void chimesFF::read_parameters(string paramfile)
{
    // Open the parameter file, run sanity checks
    
    ifstream param_file;
    param_file.open(paramfile.data());
    
    string param_file_path = get_directory_path(paramfile);

    if (rank == 0)
        cout << "chimesFF: " << "Reading parameters from file: " << paramfile << endl;
    
    if(!param_file.is_open())
    {
        if (rank == 0)
            cout << "chimesFF: " << "ERROR: Cannot open parameter file: " << paramfile << endl;
        exit(0);
    }
    
    // Declare parsing variables
    
    
    bool           found_end = false;
    string         line;
    string         tmp_str;
    vector<string> tmp_str_items;
    int            tmp_no_items;
    int            tmp_int;
    int            no_pairs;
    
    // Variables to track if penalty parameters were found in file
    bool found_penalty_dist = false;
    bool found_penalty_scaling = false;
    
    // Check that this is actually a chebyshev parameter set

    while (!found_end)
    {
        line = get_next_line(param_file);

           // Break out of loop

           if(line.find("ENDFILE") != string::npos)
        {
            if (rank == 0)
            {
                cout << "chimesFF: " << "ERROR: Could not find line containing: \" PAIRTYP: CHEBYSHEV\" " << endl;
                cout << "chimesFF: " << "       ...Is this a ChIMES force field parameter file?" << endl;
            }
            exit(0);
        }
        
        if(line.find("PAIRTYP: CHEBYSHEV") != string::npos)
        {
            tmp_no_items = split_line(line, tmp_str_items);
            
            if (tmp_no_items < 3)
            {    
                if (rank == 0)
                    cout << "chimesFF: " << "ERROR: \"PAIRTYP: CHEBYSHEV\" line must at least contain the 2-body order" << endl;
                exit(0);
            }
            
            poly_orders.push_back(stoi(tmp_str_items[2]));
            
            if (tmp_no_items >= 4)
                poly_orders.push_back(stoi(tmp_str_items[3]));

            if (tmp_no_items >= 5)
                poly_orders.push_back(stoi(tmp_str_items[4]));    
            
            while (poly_orders.size() < 3)
                poly_orders.push_back(0);
            
            if (rank == 0)
            {
                cout << "chimesFF: " << "Using respective 2, 3, and 4-body orders of: " << poly_orders[0] << " " << poly_orders[1] << " " << poly_orders[2] << endl;
            
                cout << "chimesFF: " << "Note: Ignoring polynomial domain; assuming [-1,1]" << endl;    
            }
            
            break;    
        }
    }
    
    // If we've made it to here, then this should contain Chebyshev params. Rewind and start looking for general information
        
    param_file.seekg(0);
    
    found_end = false;
    
    while (!found_end)
    {
        line = get_next_line(param_file);
        
           if(line.find("ENDFILE") != string::npos)
            break;        
    
        if(line.find("ATOM TYPES:") != string::npos)
        {
            tmp_no_items = split_line(line, tmp_str_items);
        
            natmtyps = stoi(tmp_str_items[2]);
        
            if (rank == 0)
                cout << "chimesFF: " << "Will consider " << natmtyps << " atom types:" << endl;
                
            energy_offsets.resize(natmtyps);
            
            for(int i=0; i<natmtyps; i++)
                energy_offsets[i] = 0.0;
        }
        
        if(line.find("# TYPEIDX #") != string::npos)
        {
            atmtyps.resize(natmtyps);
			masses.resize(natmtyps);
            for (int i=0; i<natmtyps; i++)
            {
                line = get_next_line(param_file);
                split_line(line, tmp_str_items);
                atmtyps[i] = tmp_str_items[1];
				masses[i]  = stod(tmp_str_items[3]);
                
                if (rank == 0)
                    cout << "chimesFF: " << "\t" << i << " " << atmtyps[i] << endl;
            }
            
        }
            
        if(line.find("ATOM PAIRS:") != string::npos)
        {
            tmp_no_items = split_line(line, tmp_str_items);
        
            no_pairs = stoi(tmp_str_items[2]);
        
            if (rank == 0)
                cout << "chimesFF: " << "Will consider " << no_pairs << " atom pair types" << endl;        
        }    
        
        if(line.find("# PAIRIDX #") != string::npos)
        {
            if(line.find("# USEOVRP #") != string::npos)
                continue;
        
            pair_params_atm_chem_1.resize(no_pairs);
            pair_params_atm_chem_2.resize(no_pairs);
            chimes_2b_cutoff      .resize(no_pairs);
            morse_var             .resize(no_pairs);
            
            ncoeffs_2b            .resize(no_pairs);
            chimes_2b_pows        .resize(no_pairs);
            chimes_2b_params      .resize(no_pairs);
            chimes_2b_cutoff      .resize(no_pairs);

            string tmp_xform_style;
            
            for (int i=0; i<no_pairs; i++)
            {
                line = get_next_line(param_file);
                
                tmp_no_items = split_line(line, tmp_str_items);

                int pair_input_version = 0;
				
                if ( tmp_no_items == 8 )
                {
					if ( rank == 0 && i == 0 ) cout << "chimesFF: Detected version 1 pair specification (with S_DELTA)\n";
					pair_input_version = 1;
                }
                else if ( tmp_no_items == 7 )
                {
					if ( rank == 0 && i == 0 ) cout << "chimesFF: Detected version 2 pair specification (no S_DELTA)\n";
					pair_input_version = 2;
                }
                else
                {
					if ( rank == 0 )
					{
						cout << "Incorrect input in line: " << line << endl;
						cout << "Expect 7 or 8 entries\n";
					}
					exit(0);
                }
            
                pair_params_atm_chem_1[i] = tmp_str_items[1];
                pair_params_atm_chem_2[i] = tmp_str_items[2];
                
                if (rank == 0)
                    cout << "chimesFF: " << "\t" << i << " " << pair_params_atm_chem_1[i] << " " << pair_params_atm_chem_2[i]<< endl;
                
                chimes_2b_cutoff[i].push_back(stod(tmp_str_items[3])); // Inner cutoff    
                chimes_2b_cutoff[i].push_back(stod(tmp_str_items[4])); // Outer cutoff

                int xform_style_idx, morse_idx;
				
                if ( pair_input_version == 1 )
                {
					xform_style_idx = 6;
					morse_idx = 7;
                }
                else if ( pair_input_version == 2 )
                {
					xform_style_idx = 5;
					morse_idx = 6;
                } 
                else
                {
					if ( rank == 0 ) cout << "Bad pair input version\n";
					exit(0);
                }
                    
                if (i==0)
                {
                    tmp_xform_style = tmp_str_items[xform_style_idx];
                }
                else if ( tmp_str_items[xform_style_idx] != tmp_xform_style)    
                {
					if (rank == 0)
						cout << "chimesFF: " << "Distance transformation style must be the same for all pair types" << endl;
					exit(0);
                }

                if (tmp_xform_style == "MORSE" )
                {
					if ( tmp_no_items > morse_idx )
						morse_var[i] = stod(tmp_str_items[morse_idx]);
					else {
						if ( rank == 0 )
							cout << "chimesFF: Missing morse lambda value in line: \n" << line << endl;
						exit(0);
					}
				}
            }
                
            xform_style = tmp_xform_style;
            
            if (rank == 0)
                cout << "chimesFF: " << "Read the following pair type information:" << endl;
            
            for (int i=0; i<no_pairs; i++)
            {
				if (rank == 0)
					cout << "chimesFF: " << "\t" << pair_params_atm_chem_1[i] << " " << pair_params_atm_chem_2[i] << " r_cut_in: " << fixed << right << setprecision(5) << chimes_2b_cutoff[i][0] << " r_cut_out: " << chimes_2b_cutoff[i][1] << " " <<  xform_style;
                
				if (xform_style == "MORSE")
				{
					if (rank == 0)
						cout << " " << morse_var[i] << endl;
				}
				else
					if (rank == 0)
						cout << endl;
			}
        }
            
        if(line.find("FCUT TYPE:") != string::npos)
        {
            tmp_no_items = split_line(line, tmp_str_items);
        
            if ( tmp_str_items[2] == "CUBIC" )
                fcut_type = fcutType::CUBIC ;
            else if ( tmp_str_items[2] == "TERSOFF" )
                fcut_type = fcutType::TERSOFF ;
            else
            {
                if ( rank == 0 ) 
                    cout << "Error: unknown FCUT TYPE: " << tmp_str_items[2] << endl ;
                exit(1) ;
            }
                    
            if (rank == 0)
                cout << "chimesFF: " << "Will use cutoff style " << tmp_str_items[2] << endl ;
            
            if (fcut_type == fcutType::TERSOFF )
            {
                fcut_var = stod(tmp_str_items[3]);
                
                if (rank == 0)
                    cout << " " << fcut_var << endl;
            }
            else
                if (rank == 0)
                    cout << endl;
        }
        
        if(line.find("PAIR CHEBYSHEV PENALTY DIST:") != string::npos)
        {    
            tmp_no_items = split_line(line, tmp_str_items);
            
            penalty_params[0] = stod(tmp_str_items[4]);
            found_penalty_dist = true;
        }
        
        if(line.find("PAIR CHEBYSHEV PENALTY SCALING:") != string::npos)
        {    
            tmp_no_items = split_line(line, tmp_str_items);
            
            penalty_params[1] = stod(tmp_str_items[4]);
            found_penalty_scaling = true;
        }
        
        if(line.find("NO ENERGY OFFSETS:") != string::npos)
        {
            int tmp_no = split_line(line, tmp_str_items);
                        
            if(stoi(tmp_str_items[tmp_no-1]) != natmtyps)
            {
                cout << "chimesFF: " << "ERROR: Number of energy offsets do not match number of atom types" << endl;
                exit(0);
            }

            // Expects atom offsets in the same order as atom types were provided originally
            
            if (rank == 0)
                cout << "chimesFF: " << "Will use single atom energy offsets: "<< endl;
            
            int tmp_idx;
            
            for (int i=0; i<natmtyps; i++)
            {
                line = get_next_line(param_file);
                split_line(line, tmp_str_items);
                tmp_idx = stoi(tmp_str_items[2]);
                
                energy_offsets[tmp_idx-1] = stod(tmp_str_items[3]);
                
                if (rank == 0)
                    cout << "chimesFF: " << "\t" << tmp_idx << " " << atmtyps[tmp_idx-1] << " " << energy_offsets[tmp_idx-1] << endl;
            }
            
        }                
    }
    
    // Output messages about penalty parameters once after file parsing
    if (rank == 0)
    {
        if (found_penalty_dist)
            cout << "chimesFF: " << "Will use penalty distance: " << penalty_params[0] << endl;
        else
            cout << "chimesFF: " << "Will use default penalty distance: " << penalty_params[0] << endl;
            
        if (found_penalty_scaling)
            cout << "chimesFF: " << "Will use penalty scaling: " << penalty_params[1] << endl;
        else
            cout << "chimesFF: " << "Will use default penalty scaling: " << penalty_params[1] << endl;
    }
    
    // Rewind and read the 2-body Chebyshev pair parameters
    
    param_file.seekg(0);
    
    found_end = false;
    
    while (!found_end)
    {
		line = get_next_line(param_file);

		if(line.find("ENDFILE") != string::npos)
			break;            
        
        if(line.find("PAIRTYPE PARAMS:") != string::npos)
        {
            tmp_no_items = split_line(line, tmp_str_items);
            
#ifdef TABULATION
            if (tmp_no_items == 7) // Then these 2B parameters are tabulated
            {
                tab_param_files.push_back(param_file_path + tmp_str_items[6]);
                
                if (rank == 0)
                {
                    cout << "chimesFF: " << "Read 2B parameters for pair: " << tmp_int << " " << tmp_str_items[3] << " " << tmp_str_items[4] << " These are tabulated in " << tab_param_files[tab_param_files.size()-1] << "*" << endl;
                    cout << "chimesFF: " << "Note: Expects penalty function to be included in tabulation" << endl;
                }
                read_2B_tab(tab_param_files[tab_param_files.size()-1]);         // Read tabulated energies
                
                read_2B_tab(tab_param_files[tab_param_files.size()-1],false);   // Read tabulated forces

                tabulate_2B = true;              
            }
            else
            {
                if (tabulate_2B)
                {
                    cout << "ERROR: All parameters of a given bodiedness must either be tabulated or not tabulated, but not a mixture of each" << endl;
                    exit(0);
                }
#endif
                
                tmp_int = stoi(tmp_str_items[2]);
            
            if (rank == 0)
                cout << "chimesFF: " << "Read 2B parameters for pair: " << tmp_int << " " << tmp_str_items[3] << " " << tmp_str_items[4] << endl;
            
            line = get_next_line(param_file);
            
            split_line(line, tmp_str_items); // Empty line
            
            ncoeffs_2b[tmp_int] = poly_orders[0];
            
            for(int i=0; i<poly_orders[0]; i++)
            {
                line = get_next_line(param_file);
                split_line(line, tmp_str_items);
                
                chimes_2b_pows  [tmp_int].push_back(stoi(tmp_str_items[0]));                
                chimes_2b_params[tmp_int].push_back(stod(tmp_str_items[1]));
                
                if (rank == 0)
                    cout << "chimesFF: " << "\t" << chimes_2b_pows[tmp_int][i] << " " << chimes_2b_params[tmp_int][i] << endl;
            }
            #ifdef TABULATION
            }
#endif
        }
        
        if(line.find("PAIRMAPS:") != string::npos)
        {
            // Read the slow map and build the fast map
            
            tmp_no_items = split_line(line, tmp_str_items);
            
            n_pair_maps = stoi(tmp_str_items[1]);
            
            atom_typ_pair_map.resize(n_pair_maps);
            atom_idx_pair_map.resize(n_pair_maps);
            
            atom_int_prpr_map.resize(n_pair_maps);
            
            if (rank == 0)
                cout << "chimesFF: " << "Built the following 2-body pair \"slow\" map:" << endl;
            
            for(int i=0; i<n_pair_maps; i++)
            {
                line = get_next_line(param_file);
                split_line(line, tmp_str_items);
                
                atom_idx_pair_map[i] = stoi(tmp_str_items[0]);
                atom_typ_pair_map[i] =      tmp_str_items[1];
                
                if (rank == 0)
                    cout << "chimesFF: " << "\t" << atom_idx_pair_map[i] << " " << atom_typ_pair_map[i] << "(i: " << i << ")" << endl;

            }

            if (rank == 0)
                cout << "chimesFF: " << "Built the following 2-body pair \"fast\" map:" << endl;
            
            atom_int_pair_map.resize((natmtyps-1)*natmtyps + (natmtyps-1) + 1); // Maximum possible pair value + a small buffer
            

            for(int i=0; i<natmtyps; i++)
            {
                for (int j=0; j<natmtyps; j++)
                {
                    // Get the pair type name for the set of atoms
                    
                    tmp_str = atmtyps[i] + atmtyps[j];

                    tmp_int = get_index(atom_typ_pair_map, tmp_str);
                    
                    atom_int_pair_map[ i*natmtyps + j ] = atom_idx_pair_map[tmp_int];
                    

                    tmp_int = get_proper_pair(atmtyps[i],atmtyps[j]);
                    
                    atom_int_prpr_map [ i*natmtyps + j ] = pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];

                    
                    if (rank == 0)
                        cout << "chimesFF: " << "\t" << tmp_str << ": " << i*natmtyps + j << " " << atom_int_pair_map[ i*natmtyps + j ] << endl;

                }
            }                        
        }
    }
    
    // Rewind and read the 3-body Chebyshev pair parameters
    
    if (poly_orders[1] > 0)
    {
        int ntrips;
        int tmp_idx;
        
        // Read parameters
        
        param_file.seekg(0);
        
        found_end = false;
    
        while (!found_end)
        {
            line = get_next_line(param_file);
        
               if(line.find("ENDFILE") != string::npos)
                break;    
            
            if(line.find("ATOM PAIR TRIPLETS:") != string::npos)
            {
                split_line(line, tmp_str_items);
                
                ntrips = stoi(tmp_str_items[3]);
                                
                ncoeffs_3b      .resize(ntrips);
                chimes_3b_powers.resize(ntrips);                
                chimes_3b_params.resize(ntrips);
                chimes_3b_cutoff.resize(ntrips);
    
                
                trip_params_atm_chems.resize(ntrips);                
                trip_params_pair_typs.resize(ntrips);
            }
            
            if(line.find("TRIPLETTYPE PARAMS:") != string::npos)
            {
                vector<int> tmp_int_vec(3);

                line = get_next_line(param_file);
                
                tmp_no_items = split_line(line, tmp_str_items);

                tmp_int = stoi(tmp_str_items[1]);

                trip_params_atm_chems[tmp_int].push_back(tmp_str_items[3]);
                trip_params_atm_chems[tmp_int].push_back(tmp_str_items[4]);
                trip_params_atm_chems[tmp_int].push_back(tmp_str_items[5]);

#ifdef TABULATION
                if (tmp_no_items == 8){  // 3B are tabulated

                    tab_param_files.push_back(param_file_path  + tmp_str_items[7]);
                    
                    if (rank == 0)
                    {
                        cout << "chimesFF: " << "Read 3B parameters for pair: " << tmp_int << " " << tmp_str_items[3] << " " << tmp_str_items[4] << " " << tmp_str_items[5] << " These are tabulated in " << tab_param_files[tab_param_files.size()-1] << "*" << endl;
                        cout << "chimesFF: " << "Note: Expects penalty function to be included in tabulation" << endl;
                    }
                    tabulate_3B = true;      
                    read_3B_tab(tab_param_files[tab_param_files.size()-1],true);         // Read tabulated energies
                    read_3B_tab(tab_param_files[tab_param_files.size()-1],false);   // Read tabulated forces
                } 
#endif
                

                    if (rank == 0)
                        cout << "chimesFF: " << "Read 3B parameters for triplet: " << tmp_int << " " << trip_params_atm_chems[tmp_int][0] << " " << trip_params_atm_chems[tmp_int][1] << " " << trip_params_atm_chems[tmp_int][2] << endl;
                    
                    line = get_next_line(param_file);
                    
                    split_line(line, tmp_str_items);

                    trip_params_pair_typs[tmp_int].push_back(tmp_str_items[1]);
                    trip_params_pair_typs[tmp_int].push_back(tmp_str_items[2]);
                    trip_params_pair_typs[tmp_int].push_back(tmp_str_items[3]);
                
		// Check for excluded triplet types
	
#ifdef TABULATION
		if(tmp_str_items[4] != "EXCLUDED:" && !tabulate_3B)
		{
#else
		if(tmp_str_items[4] != "EXCLUDED:")
		{
#endif
                	ncoeffs_3b[tmp_int] = stoi(tmp_str_items[7]);    
	
        	        get_next_line(param_file);
        	        get_next_line(param_file);
            
        	        for(int i=0; i<ncoeffs_3b[tmp_int]; i++)
        	        {
        	            line = get_next_line(param_file);
        	            split_line(line, tmp_str_items);
                    
        	            tmp_int_vec[0] = stoi(tmp_str_items[1]);
        	            tmp_int_vec[1] = stoi(tmp_str_items[2]);
        	            tmp_int_vec[2] = stoi(tmp_str_items[3]);
                    
        	            chimes_3b_powers[tmp_int].push_back(tmp_int_vec);                    
        	            chimes_3b_params[tmp_int].push_back(stod(tmp_str_items[6]));
                
        	            if (rank == 0)
        	                cout << "chimesFF: " << "\t" << chimes_3b_powers[tmp_int][i][0] << " " << chimes_3b_powers[tmp_int][i][1] << " " << chimes_3b_powers[tmp_int][i][2] << " " << chimes_3b_params[tmp_int][i] << endl;
        	        }
		}
		else if (tmp_str_items[4] == "EXCLUDED:")
        	{
		if (rank == 0)
            		cout << "chimesFF: \tType is excluded... skipping." << endl;
        	}
            }   
            
            if(line.find("TRIPMAPS:") != string::npos)
            {
                split_line(line, tmp_str_items);
                
                n_trip_maps = stoi(tmp_str_items[1]);
                
                atom_idx_trip_map.resize(n_trip_maps);
                atom_typ_trip_map.resize(n_trip_maps);
                
                if (rank == 0)                
                    cout << "chimesFF: " << "Built the following 3-body pair \"slow\" map:" << endl;
            
                for(int i=0; i<n_trip_maps; i++)
                {
                    line = get_next_line(param_file);
                    split_line(line, tmp_str_items);
                
                    atom_idx_trip_map[i] = stoi(tmp_str_items[0]);
                    atom_typ_trip_map[i] =      tmp_str_items[1];
                
                    if (rank == 0)
                        cout << "chimesFF: " << "\t" << atom_idx_trip_map[i] << " " << atom_typ_trip_map[i] << endl;
                }        
                
                if (rank == 0)
                    cout << "chimesFF: " << "Built the following 3-body pair \"fast\" map:" << endl;

                atom_int_trip_map.resize(natmtyps*natmtyps*natmtyps);

                for(int i=0; i<natmtyps; i++)
                {
                    for (int j=0; j<natmtyps; j++)
                    {
                        for(int k=0; k<natmtyps; k++)
                        {
                            // Get the trip type name for the set of atoms
                            
                            tmp_str = "";

                            tmp_int  = get_proper_pair(atmtyps[i], atmtyps[j]);
                            tmp_str += pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];    
                
                            tmp_int  = get_proper_pair(atmtyps[i], atmtyps[k]);
                            tmp_str += pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];    
                
                            tmp_int  = get_proper_pair(atmtyps[j], atmtyps[k]);
                            tmp_str += pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];            
                                            
                            tmp_int = get_index(atom_typ_trip_map, tmp_str);

                            tmp_idx = i*natmtyps*natmtyps + j*natmtyps + k;

                            atom_int_trip_map[ tmp_idx ] = atom_idx_trip_map[tmp_int];
                                                        
                            if (rank == 0)
                                cout << "chimesFF: " << "\t" << tmp_idx << " " << atom_int_trip_map[ tmp_idx  ]  << endl;
                        }
                    }
                }
            }            
        }

        // Set up cutoffs ... First set to match 2-body, then read special if they exist
        
        int atmtyp_1,  atmtyp_2,  atmtyp_3;
        int pairtyp_1, pairtyp_2, pairtyp_3;

        for(int i=0; i<ntrips; i++) 
        {   
            // Figure out the atom type index for each atom in the triplet type 
                        
            atmtyp_1 = distance(atmtyps.begin(), find(atmtyps.begin(), atmtyps.end(), trip_params_atm_chems[i][0]));   
            atmtyp_2 = distance(atmtyps.begin(), find(atmtyps.begin(), atmtyps.end(), trip_params_atm_chems[i][1]));   
            atmtyp_3 = distance(atmtyps.begin(), find(atmtyps.begin(), atmtyps.end(), trip_params_atm_chems[i][2]));  
                        
            // Figure out the corresponding 2-body pair type
            
            pairtyp_1 = atom_int_pair_map[ atmtyp_1*natmtyps + atmtyp_2 ];
            pairtyp_2 = atom_int_pair_map[ atmtyp_1*natmtyps + atmtyp_3 ];
            pairtyp_3 = atom_int_pair_map[ atmtyp_2*natmtyps + atmtyp_3 ];
    
            // Set the default inner/outer cutoffs to the corresponding 2-body value

            chimes_3b_cutoff[i].resize(2);

            chimes_3b_cutoff[i][0].push_back(chimes_2b_cutoff[pairtyp_1][0]);
            chimes_3b_cutoff[i][0].push_back(chimes_2b_cutoff[pairtyp_2][0]);
            chimes_3b_cutoff[i][0].push_back(chimes_2b_cutoff[pairtyp_3][0]);
            
            chimes_3b_cutoff[i][1].push_back(chimes_2b_cutoff[pairtyp_1][1]);
            chimes_3b_cutoff[i][1].push_back(chimes_2b_cutoff[pairtyp_2][1]);
            chimes_3b_cutoff[i][1].push_back(chimes_2b_cutoff[pairtyp_3][1]);   
        }
        
        param_file.seekg(0);
        
        int    nentries;
        double cutval;
        
        found_end = false;
        
        while (!found_end)
        {
            line = get_next_line(param_file);
        
			if(line.find("ENDFILE") != string::npos)
                break;                
            
            if(line.find("SPECIAL 3B S_MAXIM:") != string::npos)
            {
                split_line(line, tmp_str_items);
                
                if (rank == 0)
                    cout << "chimesFF: " << "Set the following special 3-body outer cutoffs: " << endl;
                
                if(tmp_str_items[3] == "ALL")
                {
                    cutval = stod(tmp_str_items[4]);
                                        
                    for(int i=0; i<ntrips; i++)
                    {
                        chimes_3b_cutoff[i][1][0] = cutval;
                        chimes_3b_cutoff[i][1][1] = cutval;
                        chimes_3b_cutoff[i][1][2] = cutval;                    
                    }
                }
                else
                {
                    nentries = stoi(tmp_str_items[4]);
                    
                    vector<string> pair_name(3);
                    vector<double> cutoffval(3);

    
                    for(int i=0; i<nentries; i++)
                    {
                        line = get_next_line(param_file);
                        
                        split_line(line, tmp_str_items);
                        
                        tmp_int = atom_idx_trip_map[distance(atom_typ_trip_map.begin(), find(atom_typ_trip_map.begin(), atom_typ_trip_map.end(), tmp_str_items[0]))];

                        pair_name[0] = tmp_str_items[1];
                        pair_name[1] = tmp_str_items[2];
                        pair_name[2] = tmp_str_items[3];
                        
                        cutoffval[0] = stod(tmp_str_items[4]);
                        cutoffval[1] = stod(tmp_str_items[5]);
                        cutoffval[2] = stod(tmp_str_items[6]);
                        
                        vector<bool>   disqualified(3,false);
                        
                        chimes_3b_cutoff[tmp_int][1][ get_index_if(trip_params_pair_typs[tmp_int], pair_name[0], disqualified) ] = cutoffval[0];
                        chimes_3b_cutoff[tmp_int][1][ get_index_if(trip_params_pair_typs[tmp_int], pair_name[1], disqualified) ] = cutoffval[1];
                        chimes_3b_cutoff[tmp_int][1][ get_index_if(trip_params_pair_typs[tmp_int], pair_name[2], disqualified) ] = cutoffval[2];
                                        
                    }
                }
                
                for(int i=0; i<ntrips; i++)
                    if (rank == 0)
                        cout << "chimesFF: " << "\t" << i << " " << chimes_3b_cutoff[i][1][0] << " " << chimes_3b_cutoff[i][1][1] << " " << chimes_3b_cutoff[i][1][2] << endl;
                
            }

            if(line.find("SPECIAL 3B S_MINIM:") != string::npos)
            {
                split_line(line, tmp_str_items);
                
                if (rank == 0)
                    cout << "chimesFF: " << "Set the following special 3-body inner cutoffs: " << endl;
                
                if(tmp_str_items[3] == "ALL")
                {
                    cutval = stod(tmp_str_items[4]);
                    
                    for(int i=0; i<ntrips; i++)
                    {
                        chimes_3b_cutoff[i][0][0] = cutval;
                        chimes_3b_cutoff[i][0][1] = cutval;
                        chimes_3b_cutoff[i][0][2] = cutval;
                        
                    }
                }
                else
                {
                    nentries = stoi(tmp_str_items[4]);
                    
                    vector<string> pair_name(3);
                    vector<double> cutoffval(3);


                    for(int i=0; i<nentries; i++)
                    {
                        line = get_next_line(param_file);
                        
                        split_line(line, tmp_str_items);
                        
                        tmp_int = atom_idx_trip_map[distance(atom_typ_trip_map.begin(), find(atom_typ_trip_map.begin(), atom_typ_trip_map.end(), tmp_str_items[0]))];
                        
                        pair_name[0] = tmp_str_items[1];
                        pair_name[1] = tmp_str_items[2];
                        pair_name[2] = tmp_str_items[3];
                        
                        cutoffval[0] = stod(tmp_str_items[4]);
                        cutoffval[1] = stod(tmp_str_items[5]);
                        cutoffval[2] = stod(tmp_str_items[6]);
                        
                        vector<bool>   disqualified(3,false);
                        
                        chimes_3b_cutoff[tmp_int][0][ get_index_if(trip_params_pair_typs[tmp_int], pair_name[0], disqualified) ] = cutoffval[0];
                        chimes_3b_cutoff[tmp_int][0][ get_index_if(trip_params_pair_typs[tmp_int], pair_name[1], disqualified) ] = cutoffval[1];
                        chimes_3b_cutoff[tmp_int][0][ get_index_if(trip_params_pair_typs[tmp_int], pair_name[2], disqualified) ] = cutoffval[2];
                
                    }
                }
                
                for(int i=0; i<ntrips; i++)
                    if (rank == 0)
                        cout << "chimesFF: " << "\t" << i << " " << chimes_3b_cutoff[i][0][0] << " " << chimes_3b_cutoff[i][0][1] << " " << chimes_3b_cutoff[i][0][2] << endl;
            }            
        }    
    }
    
    // Rewind and read the 4-body Chebyshev pair parameters

    if (poly_orders[2] > 0)
    {
        int nquads = 0;
        int tmp_idx;
        
        // Read parameters
        
        param_file.seekg(0);
        
        found_end = false;
    
        while (!found_end)
        {
            line = get_next_line(param_file);
        
            if(line.find("ENDFILE") != string::npos)
                break;
#ifdef TABULATION
            if(line.find("4B CP TABLES:") != string::npos)
            {
                split_line(line, tmp_str_items);

                int ntab = stoi(tmp_str_items[3]);

                if (rank == 0)
                    cout << "chimesFF: Will read " << ntab
                         << " CP 1D 4B tables" << endl;

                tabulate_4B_cp = true;

                for (int t=0; t<ntab; t++)
                {
                    line = get_next_line(param_file);
                    split_line(line, tmp_str_items);

                    if (tmp_str_items.size() != 8)
                    {
                        cout << "ERROR: Expected CP table line format:" << endl;
                        cout << "       <quadidx> <slot0.dat> <slot1.dat> <slot2.dat> <slot3.dat> <slot4.dat> <slot5.dat> <meta>" << endl;
                        cout << "Line: " << line << endl;
                        exit(0);
                    }

                    int quadidx = stoi(tmp_str_items[0]);

                    string slotfile[6];
                    for (int s=0; s<6; s++)
                        slotfile[s] = join_path_chimes(param_file_path, tmp_str_items[1+s]);

                    string metafile = join_path_chimes(param_file_path, tmp_str_items[7]);

                    read_4B_cp_meta(metafile, quadidx);

                    for (int s=0; s<6; s++)
                        read_4B_cp_tab(slotfile[s], quadidx, s);
                }

                continue;
            }
#endif

#ifdef TABULATION
            if (line.find("4B CP DIRECT:") != std::string::npos)
            {
                split_line(line, tmp_str_items);

                int ntab = std::stoi(tmp_str_items[3]);

                if (rank == 0)
                    std::cout << "chimesFF: Will read " << ntab
                              << " exact CP 4B factor files" << std::endl;

                tabulate_4B_cp_direct = true;

                for (int t = 0; t < ntab; t++)
                {
                    line = get_next_line(param_file);
                    split_line(line, tmp_str_items);

                    if (tmp_str_items.size() != 2)
                    {
                        std::cout << "ERROR: Expected CP-direct line format:" << std::endl;
                        std::cout << "       <quadidx> <factorfile>" << std::endl;
                        std::cout << "Line: " << line << std::endl;
                        exit(0);
                    }

                    int quadidx = std::stoi(tmp_str_items[0]);
                    std::string factorfile = join_path_chimes(param_file_path, tmp_str_items[1]);

                    read_4B_cp_direct_file(factorfile, quadidx);
                }

                continue;
            }
#endif
#ifdef TABULATION
            if(line.find("4B SVD3X3 TABLES:") != string::npos)
            {
                split_line(line, tmp_str_items);

                int ntab = stoi(tmp_str_items[3]);

                if (rank == 0)
                    cout << "chimesFF: Will read " << ntab
                         << " SVD 3|3 4B tables" << endl;

                tabulate_4B_svd3x3 = true;

                for (int t=0; t<ntab; t++)
                {
                    line = get_next_line(param_file);
                    split_line(line, tmp_str_items);

                    if (tmp_str_items.size() != 4)
                    {
                        cout << "ERROR: Expected SVD3X3 table line format:" << endl;
                        cout << "       <quadidx> <left.dat> <right.dat> <meta>" << endl;
                        cout << "Line: " << line << endl;
                        exit(0);
                    }

                    int quadidx = stoi(tmp_str_items[0]);

                    string leftfile  = join_path_chimes(param_file_path, tmp_str_items[1]);
                    string rightfile = join_path_chimes(param_file_path, tmp_str_items[2]);
                    string metafile  = join_path_chimes(param_file_path, tmp_str_items[3]);

                    read_4B_svd3x3_meta(metafile, quadidx);
                    read_4B_svd3x3_tab(leftfile,  quadidx, true);
                    read_4B_svd3x3_tab(rightfile, quadidx, false);
                }

                continue;
            }
#endif
#ifdef TABULATION
            if(line.find("4B SVD4X2 TABLES:") != string::npos)
            {
                split_line(line, tmp_str_items);

                int ntab = stoi(tmp_str_items[3]);

                if (rank == 0)
                    cout << "chimesFF: Will read " << ntab
                         << " SVD 4|2 4B tables" << endl;

                tabulate_4B_svd4x2 = true;

                for (int t=0; t<ntab; t++)
                {
                    line = get_next_line(param_file);
                    split_line(line, tmp_str_items);

                    if (tmp_str_items.size() != 4)
                    {
                        cout << "ERROR: Expected SVD4X2 table line format:" << endl;
                        cout << "       <quadidx> <left.dat> <right.dat> <meta>" << endl;
                        cout << "Line: " << line << endl;
                        exit(0);
                    }

                    int quadidx = stoi(tmp_str_items[0]);

                    string leftfile  = join_path_chimes(param_file_path, tmp_str_items[1]);
                    string rightfile = join_path_chimes(param_file_path, tmp_str_items[2]);
                    string metafile  = join_path_chimes(param_file_path, tmp_str_items[3]);

                    read_4B_svd4x2_meta(metafile, quadidx);
                    read_4B_svd4x2_tab(leftfile,  quadidx, true);
                    read_4B_svd4x2_tab(rightfile, quadidx, false);
                }

                continue;
            }
#endif

			if(line.find("ENDFILE") != string::npos)
                break;    
            
            if(line.find("ATOM PAIR QUADRUPLETS:") != string::npos)
            {
                split_line(line, tmp_str_items);
                
                nquads = stoi(tmp_str_items[3]);
                                
                ncoeffs_4b      .resize(nquads);                                 
                chimes_4b_powers.resize(nquads);                                              
                chimes_4b_params.resize(nquads);                       
                chimes_4b_cutoff.resize(nquads);                            
                
                quad_params_atm_chems.resize(nquads);                
                quad_params_pair_typs.resize(nquads);
            }
            
            if(line.find("QUADRUPLETYPE PARAMS:") != string::npos)
            {            
                line = get_next_line(param_file);
                
                split_line(line, tmp_str_items);
                
                tmp_int = stoi(tmp_str_items[1]);
                
                quad_params_atm_chems[tmp_int].push_back(tmp_str_items[3]);
                quad_params_atm_chems[tmp_int].push_back(tmp_str_items[4]);
                quad_params_atm_chems[tmp_int].push_back(tmp_str_items[5]);
                quad_params_atm_chems[tmp_int].push_back(tmp_str_items[6]);

                if (rank == 0)
                    cout << "chimesFF: " << "Read 4B parameters for quadruplets: " << tmp_int << " " << quad_params_atm_chems[tmp_int][0] << " " << quad_params_atm_chems[tmp_int][1] << " " << quad_params_atm_chems[tmp_int][2] << " " << quad_params_atm_chems[tmp_int][3]<< endl;
                
                line = get_next_line(param_file);
                
                split_line(line, tmp_str_items);
            
                quad_params_pair_typs[tmp_int].push_back(tmp_str_items[1]);
                quad_params_pair_typs[tmp_int].push_back(tmp_str_items[2]);
                quad_params_pair_typs[tmp_int].push_back(tmp_str_items[3]);
                quad_params_pair_typs[tmp_int].push_back(tmp_str_items[4]);
                quad_params_pair_typs[tmp_int].push_back(tmp_str_items[5]);
                quad_params_pair_typs[tmp_int].push_back(tmp_str_items[6]);   
		
		// Check for excluded triplet types
	
		if(tmp_str_items[7] != "EXCLUDED:")
		{		                         
	                ncoeffs_4b[tmp_int] = stoi(tmp_str_items[10]);    

	                get_next_line(param_file);
	                get_next_line(param_file);
            
	                vector<int> tmp_int_vec(6);
                
	                for(int i=0; i<ncoeffs_4b[tmp_int]; i++)
	                {                
	                    line = get_next_line(param_file);
	                    split_line(line, tmp_str_items);
                    
	                    tmp_int_vec[0] = stoi(tmp_str_items[1]);
	                    tmp_int_vec[1] = stoi(tmp_str_items[2]);
	                    tmp_int_vec[2] = stoi(tmp_str_items[3]);
	                    tmp_int_vec[3] = stoi(tmp_str_items[4]);
	                    tmp_int_vec[4] = stoi(tmp_str_items[5]);
	                    tmp_int_vec[5] = stoi(tmp_str_items[6]);
                    
	                    chimes_4b_powers[tmp_int].push_back(tmp_int_vec);                 
                    
	                    chimes_4b_params[tmp_int].push_back(stod(tmp_str_items[9]));
                
	                    if (rank == 0)
                        	cout << "chimesFF: " << "\t" << 
                        	chimes_4b_powers[tmp_int][i][0] << " " << 
                	        chimes_4b_powers[tmp_int][i][1] << " " << 
                	        chimes_4b_powers[tmp_int][i][2] << " " << 
                	        chimes_4b_powers[tmp_int][i][3] << " " << 
                	        chimes_4b_powers[tmp_int][i][4] << " " << 
                	        chimes_4b_powers[tmp_int][i][5] << " " <<                                
                	        chimes_4b_params[tmp_int][i] << endl;
                	}
		}
		else
		{
			if (rank == 0)
				cout << "chimesFF: \tType is excluded... skipping." << endl;		
		}
            }    
            
            if(line.find("QUADMAPS:") != string::npos)
            {
                split_line(line, tmp_str_items);
                
                n_quad_maps = stoi(tmp_str_items[1]);
                
                atom_idx_quad_map.resize(n_quad_maps);
                atom_typ_quad_map.resize(n_quad_maps);
                    
                if (rank == 0)            
                    cout << "chimesFF: " << "Built the following 4-body pair \"slow\" map:" << endl;
            
                for(int i=0; i<n_quad_maps; i++)
                {
                    line = get_next_line(param_file);
                    split_line(line, tmp_str_items);
                
                    atom_idx_quad_map[i] = stoi(tmp_str_items[0]);
                    atom_typ_quad_map[i] =      tmp_str_items[1];
                
                    if (rank == 0)
                        cout << "chimesFF: " << "\t" << atom_idx_quad_map[i] << " " << atom_typ_quad_map[i] << endl;
                }        
                
                if (rank == 0)
                    cout << "chimesFF: " << "Built the following 4-body pair \"fast\" map:" << endl;

                atom_int_quad_map.resize(natmtyps*natmtyps*natmtyps*natmtyps);
                
                for(int i=0; i<natmtyps; i++)
                {
                    for (int j=0; j<natmtyps; j++)
                    {
                        for(int k=0; k<natmtyps; k++)
                        {
                            for(int l=0; l<natmtyps; l++)
                            {                            
                                // Get the quad type name for the set of atoms
                            
                                tmp_str = "";
                                
                                
                                tmp_int  = get_proper_pair(atmtyps[i], atmtyps[j]);
                                tmp_str += pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];    

                                tmp_int  = get_proper_pair(atmtyps[i], atmtyps[k]);
                                tmp_str += pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];    
                
                                tmp_int  = get_proper_pair(atmtyps[i], atmtyps[l]);
                                tmp_str += pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];    
                            
                                tmp_int  = get_proper_pair(atmtyps[j], atmtyps[k]);
                                tmp_str += pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];    
                            
                                tmp_int  = get_proper_pair(atmtyps[j], atmtyps[l]);
                                tmp_str += pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];
                            
                                tmp_int  = get_proper_pair(atmtyps[k], atmtyps[l]);
                                tmp_str += pair_params_atm_chem_1[tmp_int] + pair_params_atm_chem_2[tmp_int];                                                                                                

                                tmp_int = get_index(atom_typ_quad_map, tmp_str);
                            
                                tmp_idx = i*natmtyps*natmtyps*natmtyps + j*natmtyps*natmtyps + k*natmtyps + l;

                                atom_int_quad_map[ tmp_idx ] = atom_idx_quad_map[tmp_int];

                                if (rank == 0)
                                    cout << "chimesFF: " << "\t" << tmp_idx << " " << atom_int_quad_map[ tmp_idx  ]  << endl;
                            }
                        }
                    }
                }
            }            
        }
        
        // Set up cutoffs ... First set to match 2-body, then read special if they exist
        
        int atmtyp_1,  atmtyp_2,  atmtyp_3,  atmtyp_4;
        int pairtyp_1, pairtyp_2, pairtyp_3, pairtyp_4, pairtyp_5, pairtyp_6;
        
        for(int i=0; i<nquads; i++) 
        {
            if ((int)quad_params_atm_chems[i].size() < 4 || (int)quad_params_pair_typs[i].size() < 6)
            {
                if (rank == 0)
                    cout << "WARNING: Skipping incomplete quad type " << i
                        << " during cutoff setup" << endl;
                continue;
            }

            // Figure out the atom type index for each atom in the quadruplet type 
                        
            atmtyp_1 = distance(atmtyps.begin(), find(atmtyps.begin(), atmtyps.end(), quad_params_atm_chems[i][0]));    
            atmtyp_2 = distance(atmtyps.begin(), find(atmtyps.begin(), atmtyps.end(), quad_params_atm_chems[i][1]));    
            atmtyp_3 = distance(atmtyps.begin(), find(atmtyps.begin(), atmtyps.end(), quad_params_atm_chems[i][2]));    
            atmtyp_4 = distance(atmtyps.begin(), find(atmtyps.begin(), atmtyps.end(), quad_params_atm_chems[i][3]));    
                        
            // Figure out the corresponding 2-body pair type
            
            pairtyp_1 = atom_int_pair_map[ atmtyp_1*natmtyps + atmtyp_2 ];
            pairtyp_2 = atom_int_pair_map[ atmtyp_1*natmtyps + atmtyp_3 ];
            pairtyp_3 = atom_int_pair_map[ atmtyp_1*natmtyps + atmtyp_4 ];
            pairtyp_4 = atom_int_pair_map[ atmtyp_2*natmtyps + atmtyp_3 ];
            pairtyp_5 = atom_int_pair_map[ atmtyp_2*natmtyps + atmtyp_4 ];
            pairtyp_6 = atom_int_pair_map[ atmtyp_3*natmtyps + atmtyp_4 ];            
    
            // Set the default inner/outer cutoffs to the corresponding 2-body value                    

            chimes_4b_cutoff[i].resize(2);            

            chimes_4b_cutoff[i][0].push_back(chimes_2b_cutoff[pairtyp_1][0]);
            chimes_4b_cutoff[i][0].push_back(chimes_2b_cutoff[pairtyp_2][0]);
            chimes_4b_cutoff[i][0].push_back(chimes_2b_cutoff[pairtyp_3][0]);
            chimes_4b_cutoff[i][0].push_back(chimes_2b_cutoff[pairtyp_4][0]);
            chimes_4b_cutoff[i][0].push_back(chimes_2b_cutoff[pairtyp_5][0]);
            chimes_4b_cutoff[i][0].push_back(chimes_2b_cutoff[pairtyp_6][0]);              
            
            chimes_4b_cutoff[i][1].push_back(chimes_2b_cutoff[pairtyp_1][1]);
            chimes_4b_cutoff[i][1].push_back(chimes_2b_cutoff[pairtyp_2][1]);
            chimes_4b_cutoff[i][1].push_back(chimes_2b_cutoff[pairtyp_3][1]);          
            chimes_4b_cutoff[i][1].push_back(chimes_2b_cutoff[pairtyp_4][1]);
            chimes_4b_cutoff[i][1].push_back(chimes_2b_cutoff[pairtyp_5][1]);
            chimes_4b_cutoff[i][1].push_back(chimes_2b_cutoff[pairtyp_6][1]);                                              
        }
        
        param_file.seekg(0);
        
        int    nentries;
        double cutval;
        
        found_end = false;
        
        while (!found_end)
        {
			line = get_next_line(param_file);
        
			if(line.find("ENDFILE") != string::npos)
                break;                
            
            if(line.find("SPECIAL 4B S_MAXIM:") != string::npos)
            {
                split_line(line, tmp_str_items);
                
                if (rank == 0)
                    cout << "chimesFF: " << "Set the following special 4-body outer cutoffs: " << endl;
                
                if(tmp_str_items[3] == "ALL")
                {
                    cutval = stod(tmp_str_items[4]);
                                        
                    for(int i=0; i<nquads; i++)
                    {                
                        if ((int)chimes_4b_cutoff[i].size() < 2 || (int)chimes_4b_cutoff[i][1].size() < 6)
                        {
                            if (rank == 0)
                                cout << "WARNING: Skipping ALL special 4B S_MAXIM for incomplete quad type " << i << endl;
                            continue;
                        }

                        chimes_4b_cutoff[i][1][0] = cutval;
                        chimes_4b_cutoff[i][1][1] = cutval;
                        chimes_4b_cutoff[i][1][2] = cutval;
                        chimes_4b_cutoff[i][1][3] = cutval;
                        chimes_4b_cutoff[i][1][4] = cutval;
                        chimes_4b_cutoff[i][1][5] = cutval;                                                      
                    }
                }
                else
                {
                    nentries = stoi(tmp_str_items[4]);
                    
                    vector<string> pair_name(6);
                    vector<double> cutoffval(6);

                    for(int i=0; i<nentries; i++)
                    {
                        line = get_next_line(param_file);
                        
                        split_line(line, tmp_str_items);
                        
                        auto it = find(atom_typ_quad_map.begin(), atom_typ_quad_map.end(), tmp_str_items[0]);
                        if (it == atom_typ_quad_map.end())
                        {
                            if (rank == 0)
                                cout << "WARNING: Could not find SPECIAL 4B S_MAXIM quad name " << tmp_str_items[0] << endl;
                            continue;
                        }

                        tmp_int = atom_idx_quad_map[distance(atom_typ_quad_map.begin(), it)];

                        if (tmp_int < 0 || tmp_int >= nquads)
                        {
                            if (rank == 0)
                                cout << "WARNING: SPECIAL 4B S_MAXIM quad index out of range: " << tmp_int << endl;
                            continue;
                        }

                        if ((int)quad_params_pair_typs[tmp_int].size() < 6 || (int)chimes_4b_cutoff[tmp_int].size() < 2 || (int)chimes_4b_cutoff[tmp_int][1].size() < 6)
                        {
                            if (rank == 0)
                                cout << "WARNING: Skipping SPECIAL 4B S_MAXIM for incomplete quad type " << tmp_int << endl;
                            continue;
                        }

                        pair_name[0] = tmp_str_items[1];
                        pair_name[1] = tmp_str_items[2];
                        pair_name[2] = tmp_str_items[3];
                        pair_name[3] = tmp_str_items[4];
                        pair_name[4] = tmp_str_items[5];
                        pair_name[5] = tmp_str_items[6];
                        
                        cutoffval[0] = stod(tmp_str_items[7 ]);
                        cutoffval[1] = stod(tmp_str_items[8 ]);
                        cutoffval[2] = stod(tmp_str_items[9 ]);
                        cutoffval[3] = stod(tmp_str_items[10]);
                        cutoffval[4] = stod(tmp_str_items[11]);
                        cutoffval[5] = stod(tmp_str_items[12]);
                        
                        vector<bool>   disqualified(6,false);
                        
                        chimes_4b_cutoff[tmp_int][1][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[0], disqualified) ] = cutoffval[0];
                        chimes_4b_cutoff[tmp_int][1][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[1], disqualified) ] = cutoffval[1];
                        chimes_4b_cutoff[tmp_int][1][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[2], disqualified) ] = cutoffval[2];    
                        chimes_4b_cutoff[tmp_int][1][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[3], disqualified) ] = cutoffval[3];
                        chimes_4b_cutoff[tmp_int][1][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[4], disqualified) ] = cutoffval[4];
                        chimes_4b_cutoff[tmp_int][1][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[5], disqualified) ] = cutoffval[5];
					}
                }
                
                for(int i=0; i<nquads; i++)
                {                
                    if ((int)chimes_4b_cutoff[i].size() < 2 || (int)chimes_4b_cutoff[i][1].size() < 6)
                        continue;

                    if (rank == 0)
                        cout << "chimesFF: " << "\t" << i << " " 
                        << chimes_4b_cutoff[i][1][0] << " " 
                        << chimes_4b_cutoff[i][1][1] << " " 
                        << chimes_4b_cutoff[i][1][2] << " " 
                        << chimes_4b_cutoff[i][1][3] << " " 
                        << chimes_4b_cutoff[i][1][4] << " " 
                        << chimes_4b_cutoff[i][1][5] << endl;
                }                
            }

            if(line.find("SPECIAL 4B S_MINIM:") != string::npos)
            {
                split_line(line, tmp_str_items);
                
                if (rank == 0)
                    cout << "chimesFF: " << "Set the following special 4-body inner cutoffs: " << endl;
                
                if(tmp_str_items[3] == "ALL")
                {
                    cutval = stod(tmp_str_items[4]);
                    
                    for(int i=0; i<nquads; i++)
                    {                
                        if ((int)chimes_4b_cutoff[i].size() < 2 || (int)chimes_4b_cutoff[i][0].size() < 6)
                        {
                            if (rank == 0)
                                cout << "WARNING: Skipping ALL special 4B S_MINIM for incomplete quad type " << i << endl;
                            continue;
                        }

                        chimes_4b_cutoff[i][0][0] = cutval;
                        chimes_4b_cutoff[i][0][1] = cutval;
                        chimes_4b_cutoff[i][0][2] = cutval;
                        chimes_4b_cutoff[i][0][3] = cutval;
                        chimes_4b_cutoff[i][0][4] = cutval;
                        chimes_4b_cutoff[i][0][5] = cutval;                         
                    }
                }
                else
                {
                    nentries = stoi(tmp_str_items[4]);
                    
                    vector<string> pair_name(6);
                    vector<double> cutoffval(6);

					for(int i=0; i<nquads; i++)
                    {
                        if ((int)chimes_4b_cutoff[i].size() >= 2 && (int)chimes_4b_cutoff[i][0].size() >= 6)
					{
						chimes_4b_cutoff[i][0][0] = -1.0;
						chimes_4b_cutoff[i][0][1] = -1.0;
						chimes_4b_cutoff[i][0][2] = -1.0;
						chimes_4b_cutoff[i][0][3] = -1.0;
						chimes_4b_cutoff[i][0][4] = -1.0;
						chimes_4b_cutoff[i][0][5] = -1.0;
					}
                    }

                    for(int i=0; i<nentries; i++)
                    {
                        line = get_next_line(param_file);
                        
                        split_line(line, tmp_str_items);
                        
                        auto it = find(atom_typ_quad_map.begin(), atom_typ_quad_map.end(), tmp_str_items[0]);
                        if (it == atom_typ_quad_map.end())
                        {
                            if (rank == 0)
                                cout << "WARNING: Could not find SPECIAL 4B S_MINIM quad name " << tmp_str_items[0] << endl;
                            continue;
                        }

                        tmp_int = atom_idx_quad_map[distance(atom_typ_quad_map.begin(), it)];

                        if (tmp_int < 0 || tmp_int >= nquads)
                        {
                            if (rank == 0)
                                cout << "WARNING: SPECIAL 4B S_MINIM quad index out of range: " << tmp_int << endl;
                            continue;
                        }

                        if ((int)quad_params_pair_typs[tmp_int].size() < 6 || (int)chimes_4b_cutoff[tmp_int].size() < 2 || (int)chimes_4b_cutoff[tmp_int][0].size() < 6)
                        {
                            if (rank == 0)
                                cout << "WARNING: Skipping SPECIAL 4B S_MINIM for incomplete quad type " << tmp_int << endl;
                            continue;
                        }

                        pair_name[0] = tmp_str_items[1];
                        pair_name[1] = tmp_str_items[2];
                        pair_name[2] = tmp_str_items[3];
                        pair_name[3] = tmp_str_items[4];
                        pair_name[4] = tmp_str_items[5];
                        pair_name[5] = tmp_str_items[6];
                        
                        cutoffval[0] = stod(tmp_str_items[7 ]);
                        cutoffval[1] = stod(tmp_str_items[8 ]);
                        cutoffval[2] = stod(tmp_str_items[9 ]);
                        cutoffval[3] = stod(tmp_str_items[10]);
                        cutoffval[4] = stod(tmp_str_items[11]);
                        cutoffval[5] = stod(tmp_str_items[12]);
                        
                        vector<bool>   disqualified(6,false);
                        
                        chimes_4b_cutoff[tmp_int][0][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[0], disqualified) ] = cutoffval[0];
                        chimes_4b_cutoff[tmp_int][0][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[1], disqualified) ] = cutoffval[1];
                        chimes_4b_cutoff[tmp_int][0][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[2], disqualified) ] = cutoffval[2];    
                        chimes_4b_cutoff[tmp_int][0][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[3], disqualified) ] = cutoffval[3];
                        chimes_4b_cutoff[tmp_int][0][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[4], disqualified) ] = cutoffval[4];
                        chimes_4b_cutoff[tmp_int][0][ get_index_if(quad_params_pair_typs[tmp_int], pair_name[5], disqualified) ] = cutoffval[5];                     
                    }
                }
                
                for(int i=0; i<nquads; i++)
                {                
                    if ((int)chimes_4b_cutoff[i].size() < 2 || (int)chimes_4b_cutoff[i][0].size() < 6)
                        continue;

                    if (rank == 0)
                        cout << "chimesFF: " << "\t" << i << " " 
                        << chimes_4b_cutoff[i][0][0] << " " 
                        << chimes_4b_cutoff[i][0][1] << " " 
                        << chimes_4b_cutoff[i][0][2] << " " 
                        << chimes_4b_cutoff[i][0][3] << " " 
                        << chimes_4b_cutoff[i][0][4] << " " 
                        << chimes_4b_cutoff[i][0][5] << endl;
                }                
            }            
        }    
    }
    
    param_file.close();    
}

void chimesFF::set_polys_out_of_range(vector<double> &Tn, vector<double> &Tnd, double dx, double x, int poly_order, double inner_cutoff, double exprlen, double dx_dr)
{
    //  Sets the value of the Chebyshev polynomials (Tn) and their derivatives (Tnd) when dx is < inner_cutoff.
    //  Tnd is the derivative with respect to the interatomic distance, not the transformed distance (x).
    //	
    //  The derivative Tnd is continuously set to zero inside the cutoff.
    //  The exponential smoothing distance is set to ChimesFF::inner_smooth_distance.
    //  x, exprlen, and dx_dr are evaluated at the inner cutoff.
    //	
    //  dx is the pair distance, which is assumed to be less than inner_cutoff.
    Tn[0] = 1.0;
    Tn[1] = x;

    // Start the derivative setup. Set the first two 1st-kind Cheby's equal to the first two of the 2nd-kind

    Tnd[0] = 1.0;
    Tnd[1] = 2.0 * x;
    
    // Use recursion to set up the higher n-value Tn and Tnd's
    for ( int i = 2; i <= poly_order; i++ ) 
    {
        Tn[i]  = 2.0 * x *  Tn[i-1] -  Tn[i-2];
        Tnd[i] = 2.0 * x * Tnd[i-1] - Tnd[i-2];
    }
    
    // Now multiply by n to convert Tnd's to actual derivatives of Tn

    for ( int i = poly_order; i >= 1; i-- ) 
        Tnd[i] = i * dx_dr * Tnd[i-1];

    Tnd[0] = 0.0;

    // Exponential damping of the derivative.
    double damp_fac = exp( (dx-inner_cutoff) / inner_smooth_distance ) ;
      
    // Correct Tn outside of the range using the damping factor.
    for ( int i = 0 ; i <= poly_order ; i++ )
    {
        Tn[i]  += inner_smooth_distance * (damp_fac-1.0)  * Tnd[i] ;
        Tnd[i] *= damp_fac ;
    }     
}

inline double chimesFF::dr2_3B(const double *dr2, int i, int j, int k, int l)
{
    // Access the dr2 distance tensor for a 3 body interaction.
    return(dr2[i*CHDIM*3*CHDIM + j*3*CHDIM + k*CHDIM + l]) ;
}

inline double chimesFF::dr2_4B(const double *dr2, int i, int j, int k, int l)
{
    // Access the dr2 distance tensor for a 4 body interaction.
    return(dr2[i*CHDIM*6*CHDIM + j*6*CHDIM + k*CHDIM + l]) ;
}

inline void chimesFF::init_distance_tensor(double *dr2, const vector<double> & dr, int npairs)
{
    for ( int i = 0 ; i < npairs ; i++ )
        for ( int j = 0 ; j < CHDIM ; j++ )
            for ( int k = 0 ; k < npairs ; k++ )
                for ( int l = 0 ; l < CHDIM ; l++ )
                    dr2[i* CHDIM * npairs * CHDIM + j * npairs * CHDIM + k * CHDIM + l] = dr[i*CHDIM+j] * dr[k*CHDIM+l] ;
}

void chimesFF::compute_1B(const int typ_idx, double & energy )
{
    // Compute 1b (input: a single atom type index... outputs (updates) energy

    energy += energy_offsets[typ_idx];
}

// Overload for calls from LAMMPS                 
void chimesFF::compute_2B(const double dx, const vector<double> & dr, const vector<int> typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes2BTmp &tmp)
{              
    double dummy_force_scalar;
#ifdef FINGERPRINT
    vector<vector<double>> dummy_clusters_2b;
    bool dummy_fingerprint = false;
#endif
    compute_2B(dx, dr, typ_idxs, force, stress, energy, tmp, dummy_force_scalar
                #ifdef FINGERPRINT
                    , dummy_clusters_2b, dummy_fingerprint
                #endif
                );                                                               
}
void chimesFF::compute_2B(const double dx, const vector<double> & dr, const vector<int> typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes2BTmp &tmp, double & force_scalar_in
                            #ifdef FINGERPRINT
                                , vector<vector<double>> & clusters_2b, bool fingerprint
                            #endif
                            )
{
    // Compute 2b (input: 2 atoms or distances, corresponding types... outputs (updates) force, acceleration, energy, stress
    //
    // Input parameters:
    //
    // dx: Scalar (pair distance)
    // dr: 1d-Array (pair distance: [x, y, and z-component]) 
    // Force: [natoms in interaction set][x,y, and z-component] *note
    // Stress [sxx, sxy, sxz, syy, syz, szz]  *note
    // Energy: Scalar; energy for interaction set
    // Tmp: Temporary storage for calculation.
    
    // Assumes atom indices start from zero
    // Assumes distances are atom_2 - atom_1
    //
    // *note: force is a packed array of coordinates.

    int     pair_idx;    
    double  fcut;
    double  fcutderiv;

    // tmp.resize(poly_orders[0]+1) ;
    
    // Use references for readability.
    vector<double> &Tn = tmp.Tn ;
    vector<double> &Tnd = tmp.Tnd ;
    
    pair_idx = atom_int_pair_map[ typ_idxs[0]*natmtyps + typ_idxs[1] ];

    if (dx >= chimes_2b_cutoff[pair_idx][1])
        return;    

#ifdef FINGERPRINT
    if (fingerprint) {
        // Construct the vector directly without temporaries
        clusters_2b.emplace_back(initializer_list<double>{
            dx,
            static_cast<double>(typ_idxs[0]),
            static_cast<double>(typ_idxs[1])
        });
    }
#endif

    set_cheby_polys(Tn, Tnd, dx, morse_var[pair_idx], chimes_2b_cutoff[pair_idx][0], chimes_2b_cutoff[pair_idx][1], poly_orders[0]);  

    get_fcut(dx, chimes_2b_cutoff[pair_idx][1], fcut, fcutderiv);

    double dx_inv = ( dx > 0.0 ) ? 1.0 / dx : 1e20 ;
    
    for(int coeffs=0; coeffs<ncoeffs_2b[pair_idx]; coeffs++)
    {
        double coeff_val = chimes_2b_params[pair_idx][coeffs];        
        
        energy += coeff_val * fcut * Tn[ chimes_2b_pows[pair_idx][coeffs]+1 ];
                                                
        double deriv = fcut * Tnd[ chimes_2b_pows[pair_idx][coeffs]+1 ]  + fcutderiv * Tn[ chimes_2b_pows[pair_idx][coeffs]+1 ];    

        double force_scalar = coeff_val * deriv * dx_inv ; 

        force[0*CHDIM+0] += force_scalar * dr[0];
        force[0*CHDIM+1] += force_scalar * dr[1];
        force[0*CHDIM+2] += force_scalar * dr[2];
        
        force[1*CHDIM+0] -= force_scalar * dr[0];
        force[1*CHDIM+1] -= force_scalar * dr[1];
        force[1*CHDIM+2] -= force_scalar * dr[2];
        
        // xx xy xz yy yz zz
        // 0  1  2  3  4  5
        
        // xx xy xz yx yy yz zx zy zz
        // 0  1  2  3  4  5  6  7  8
        // *           *           *
        
        stress[0] -= force_scalar * dr[0] * dr[0]; // xx tensor component
        stress[1] -= force_scalar * dr[0] * dr[1]; // xy tensor component 
        stress[2] -= force_scalar * dr[0] * dr[2]; // xz tensor component
        stress[3] -= force_scalar * dr[1] * dr[1]; // yy tensor component
        stress[4] -= force_scalar * dr[1] * dr[2]; // yz tensor component
        stress[5] -= force_scalar * dr[2] * dr[2]; // zz tensor component
            
    }

    double E_penalty = 0.0 ;
    double force_scalar ;
    get_penalty(dx, pair_idx, E_penalty , force_scalar); 

    if ( E_penalty > 0.0 ) 
    {
        energy += E_penalty;

        force_scalar /= dx ;

        // Note: force_scalar is negative (LEF) 7/30/21.
        force[0*CHDIM+0] += force_scalar * dr[0];
        force[0*CHDIM+1] += force_scalar * dr[1];
        force[0*CHDIM+2] += force_scalar * dr[2];
        
        force[1*CHDIM+0] -= force_scalar * dr[0];
        force[1*CHDIM+1] -= force_scalar * dr[1];
        force[1*CHDIM+2] -= force_scalar * dr[2];

        // Update stress according to penalty force. (LEF) 07/30/21
        stress[0] -= force_scalar  * dr[0] * dr[0]; // xx tensor component
        stress[1] -= force_scalar  * dr[0] * dr[1]; // xy tensor component 
        stress[2] -= force_scalar  * dr[0] * dr[2]; // xz tensor component
        stress[3] -= force_scalar  * dr[1] * dr[1]; // yy tensor component
        stress[4] -= force_scalar  * dr[1] * dr[2]; // yz tensor component
        stress[5] -= force_scalar  * dr[2] * dr[2]; // zz tensor component

    }
    
    force_scalar_in = force_scalar;
}
#ifdef TABULATION
void chimesFF::compute_2B_tab(const double dx, const vector<double> & dr, const vector<int> typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes2BTmp &tmp)
{              
    double dummy_force_scalar;
    compute_2B_tab(dx, dr, typ_idxs, force, stress, energy, tmp, dummy_force_scalar);                                                               
}
void chimesFF::compute_2B_tab(const double dx, const vector<double> & dr, const vector<int> typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes2BTmp &tmp, double & force_scalar_in)
{
    // Compute 2b (input: 2 atoms or distances, corresponding types... outputs (updates) force, acceleration, energy, stress
    //
    // Input parameters:
    //
    // dx: Scalar (pair distance)
    // dr: 1d-Array (pair distance: [x, y, and z-component]) 
    // Force: [natoms in interaction set][x,y, and z-component] *note
    // Stress [sxx, sxy, sxz, syy, syz, szz]  *note
    // Energy: Scalar; energy for interaction set
    // Tmp: Temporary storage for calculation.
    
    // Assumes atom indices start from zero
    // Assumes distances are atom_2 - atom_1
    //
    // *note: force is a packed array of coordinates.

    int     pair_idx;    
    double  fcut;
    double  fcutderiv;


    pair_idx = atom_int_pair_map[ typ_idxs[0]*natmtyps + typ_idxs[1] ];

    if (dx >= chimes_2b_cutoff[pair_idx][1])
        return;    

    // Look up/interpolate for energy and force scalar

    energy              += get_tab_2B(pair_idx, dx, true);
    double force_scalar  = get_tab_2B(pair_idx, dx, false); 

    force[0*CHDIM+0] += force_scalar * dr[0];
    force[0*CHDIM+1] += force_scalar * dr[1];
    force[0*CHDIM+2] += force_scalar * dr[2];
    
    force[1*CHDIM+0] -= force_scalar * dr[0];
    force[1*CHDIM+1] -= force_scalar * dr[1];
    force[1*CHDIM+2] -= force_scalar * dr[2];
    
    // xx xy xz yy yz zz
    // 0  1  2  3  4  5
    
    // xx xy xz yx yy yz zx zy zz
    // 0  1  2  3  4  5  6  7  8
    // *           *           *
    
    stress[0] -= force_scalar * dr[0] * dr[0]; // xx tensor component
    stress[1] -= force_scalar * dr[0] * dr[1]; // xy tensor component 
    stress[2] -= force_scalar * dr[0] * dr[2]; // xz tensor component
    stress[3] -= force_scalar * dr[1] * dr[1]; // yy tensor component
    stress[4] -= force_scalar * dr[1] * dr[2]; // yz tensor component
    stress[5] -= force_scalar * dr[2] * dr[2]; // zz tensor component

    double E_penalty = 0.0;
    get_penalty(dx, pair_idx, E_penalty , force_scalar); // true: just check, don't modify energy or force 
    /*
    if ( E_penalty > 0.0 ) 
    {
        energy += E_penalty;

        force_scalar /= dx ;
        
        // Note: force_scalar is negative (LEF) 7/30/21.
        force[0*CHDIM+0] += force_scalar * dr[0];
        force[0*CHDIM+1] += force_scalar * dr[1];
        force[0*CHDIM+2] += force_scalar * dr[2];
        
        force[1*CHDIM+0] -= force_scalar * dr[0];
        force[1*CHDIM+1] -= force_scalar * dr[1];
        force[1*CHDIM+2] -= force_scalar * dr[2];

        // Update stress according to penalty force. (LEF) 07/30/21
        stress[0] -= force_scalar  * dr[0] * dr[0]; // xx tensor component
        stress[1] -= force_scalar  * dr[0] * dr[1]; // xy tensor component 
        stress[2] -= force_scalar  * dr[0] * dr[2]; // xz tensor component
        stress[3] -= force_scalar  * dr[1] * dr[1]; // yy tensor component
        stress[4] -= force_scalar  * dr[1] * dr[2]; // yz tensor component
        stress[5] -= force_scalar  * dr[2] * dr[2]; // zz tensor component

    }
    */
    
    force_scalar_in = force_scalar;
}

double chimesFF::get_tab_2B(int pair_idx, double rij, bool for_energy)
{
    // Perform binary search to find the appropriate interval
    
    auto it = lower_bound(tab_r[pair_idx].begin(), tab_r[pair_idx].end(), rij);
    int   i = distance(tab_r[pair_idx].begin(), it);


    // Ensure rij is in the valid range and handle things if it is not

    if (it == tab_r[pair_idx].end())
        return 0.0;
    else if (it == tab_r[pair_idx].begin())
    {
        //throw out_of_range("x_point is outside the range of x data.");
        cout << "Distance is outside the tabulated range" << endl;
        cout << rij << endl;
        exit(0);
    }
        
    if (rij == *it && i > 0)  // Adjust index i to point to the beginning of the interval ... If x_point is exactly a value in x, move left to the interval start
        i--;

    // Compute local spline coefficients a, b, c and d for the interval [x[i], x[i+1]]
    
    vector<double>& y = for_energy ? tab_e[pair_idx] : tab_f[pair_idx]; // operate on tab_e or tab_f depending on the value of for_energy
    
    // Ensure i is in the valid range and handle things if it is not
    if (i >= tab_r[pair_idx].size() - 1)
        return 0.0;
    
    else if (i <= 0)
    {
        //throw out_of_range("Index i is out of range for computing coefficients.");
        cout << "Index for energy is outside the tabulated range" << endl;
        cout << i << endl;
        exit(0);
    }

    double h      = tab_r[pair_idx][i + 1] - tab_r[pair_idx][i]; // Step size for the interval
    double alpha  = (3 * (y[i + 1] - y[i]) / h) - (3 * (y[i] - y[i - 1]) / (tab_r[pair_idx][i] - tab_r[pair_idx][i - 1]));
    double l      = 2 * (tab_r[pair_idx][i + 1] - tab_r[pair_idx][i - 1]) - h;
    double mu     = h / l;
    double z      = alpha / l;
    double c_prev = 0.0; // Assuming natural spline boundary conditions
    double c = z - mu * c_prev;
    double b = (y[i + 1] - y[i]) / h - h * (c + 2 * c_prev) / 3.0;
    double d = (c - c_prev) / (3.0 * h);
    double a = y[i];

    // Calculate the difference between the target x and the lower bound of the interval
    double dx = rij - tab_r[pair_idx][i];

    // Interpolate the target y value using the spline polynomial
    return a + b * dx + c * dx * dx + d * dx * dx * dx;
}
#endif




// Overload for calls from LAMMPS  
void chimesFF::compute_3B(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes3BTmp &tmp)
{
	vector<double> dummy_force_scalar(3);
#ifdef FINGERPRINT
    vector<vector<double>> dummy_clusters_3b;
    bool dummy_fingerprint = false;
#endif
	compute_3B(dx, dr, typ_idxs, force, stress, energy, tmp, dummy_force_scalar
               #ifdef FINGERPRINT
                    , dummy_clusters_3b,  dummy_fingerprint
               #endif
               );
}
void chimesFF::compute_3B(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes3BTmp &tmp, vector<double> & force_scalar_in
                #ifdef FINGERPRINT
                    , vector<vector<double>> & clusters_3b, bool fingerprint
                #endif
                )
{
    // Compute 3b (input: 3 atoms or distances, corresponding types... outputs (updates) force, acceleration, energy, stress
    //
    // Input parameters:
    //
    // dx_ij: Scalar (pair distance)
    // dr_ij: 1d-Array (pair distance: [x, y, and z-component])
    // Force: [natoms in interaction set][x,y, and z-component] *note
    // Stress [sxx, sxy, sxz, syy, syz, szz] 
    // Energy: Scalar; energy for interaction set
    // Tmp: Temporary storage for 3-body interactions.
    
    // Assumes atom indices start from zero
    // Assumes distances are atom_2 - atom_1
    //
    // *note: force and dr are packed vectors of coordinates.
    
    const int natoms = 3;                   // Number of atoms in an interaction set
    const int npairs = natoms*(natoms-1)/2; // Number of pairs in an interaction set
    
    // tmp.resize(poly_orders[1]) ;
    
    vector<double> &Tn_ij  = tmp.Tn_ij ;
    vector<double> &Tn_ik  = tmp.Tn_ik ;
    vector<double> &Tn_jk  = tmp.Tn_jk ;   // The Chebyshev polymonials
    vector<double> &Tnd_ij = tmp.Tnd_ij ;
    vector<double> &Tnd_ik = tmp.Tnd_ik ;
    vector<double> &Tnd_jk = tmp.Tnd_jk ;  // The Chebyshev polymonial derivatives

    // Avoid allocating vector quantities.  Heap memory allocation is slow on the GPU.
    // fixed-length C arrays are allocated on the stack.
    double fcut[npairs] ;
    double fcutderiv[npairs] ;
    double deriv[npairs];

#if DEBUG == 1  
    if ( dr.size() != 9 )
    {
        cout << "Error: dr should have length = 9.  Current length = " << dr.size() << endl ;
        exit(0) ;
    }
#endif

    int type_idx =  typ_idxs[0]*natmtyps*natmtyps + typ_idxs[1]*natmtyps + typ_idxs[2] ;
    int tripidx = atom_int_trip_map[type_idx];

    if(tripidx < 0)    // Skipping an excluded interaction
        return;
        
    // Check whether cutoffs are within allowed ranges
    vector<int> & mapped_pair_idx = pair_int_trip_map[type_idx] ;

     double cutoff_0  = chimes_3b_cutoff[ tripidx ][1][mapped_pair_idx[0]];
     double cutoff_00 = chimes_3b_cutoff[ tripidx ][0][mapped_pair_idx[0]];
    if (dx[0] >= cutoff_0)    // ij
        return;    
     double cutoff_1  = chimes_3b_cutoff[ tripidx ][1][mapped_pair_idx[1]];
     double cutoff_01 = chimes_3b_cutoff[ tripidx ][0][mapped_pair_idx[1]];
    if (dx[1] >= cutoff_1)    // ik
        return;    
     double cutoff_2  = chimes_3b_cutoff[ tripidx ][1][mapped_pair_idx[2]];
     double cutoff_02 = chimes_3b_cutoff[ tripidx ][0][mapped_pair_idx[2]];
    if (dx[2] >= cutoff_2)    // jk
        return;    
#ifdef FINGERPRINT
    if (fingerprint) {
        // Most efficient version - construct in-place with emplace_back
            clusters_3b.emplace_back(std::initializer_list<double>{
            dx[0], dx[1], dx[2],  // Assuming dx is a vector of 3 distances
            static_cast<double>(typ_idxs[0]),
            static_cast<double>(typ_idxs[1]),
            static_cast<double>(typ_idxs[2])});
        }
#endif
     
 int pair_type_1 = atom_int_pair_map[ typ_idxs[0]*natmtyps + typ_idxs[1] ];;
 int pair_type_2 = atom_int_pair_map[ typ_idxs[0]*natmtyps + typ_idxs[2] ];
 int pair_type_3 = atom_int_pair_map[ typ_idxs[1]*natmtyps + typ_idxs[2] ];
 int order       = poly_orders[1];

     
    // At this point, all distances are within allowed ranges. We can now proceed to the force/stress/energy calculation

#ifdef USE_DISTANCE_TENSOR  
    // Tensor product of displacement vectors.
    double dr2[CHDIM*CHDIM*npairs*npairs] ;
    init_distance_tensor(dr2, dr, npairs) ;
#endif


    // Set up the polynomials


    set_cheby_polys(Tn_ij, Tnd_ij, dx[0], morse_var[pair_type_1], cutoff_00, cutoff_0, order);
    set_cheby_polys(Tn_ik, Tnd_ik, dx[1], morse_var[pair_type_2], cutoff_01, cutoff_1, order);
    set_cheby_polys(Tn_jk, Tnd_jk, dx[2], morse_var[pair_type_3], cutoff_02, cutoff_2, order);
    
    // Set up the smoothing functions
        
    get_fcut(dx[0], cutoff_0, fcut[0], fcutderiv[0]);
    get_fcut(dx[1], cutoff_1, fcut[1], fcutderiv[1]);
    get_fcut(dx[2], cutoff_2, fcut[2], fcutderiv[2]);
    double fcut_all =  fcut[0] * fcut[1] * fcut[2] ;

    // Product of 2 fcuts divided by dx. Index i = product of all fcuts except i.
    double fcut_2[npairs] ;
    fcut_2[0] = fcut[1] * fcut[2] / dx[0] ;
    fcut_2[1] = fcut[0] * fcut[2] / dx[1] ;
    fcut_2[2] = fcut[0] * fcut[1] / dx[2] ;

    // Start the force/stress/energy calculation
    double coeff;
    int powers[npairs] ;
    double force_scalar[npairs] ;

         double fscalar_0 = force_scalar[0];
         double fscalar_1 = force_scalar[1];
         double fscalar_2 = force_scalar[2];

    for(int coeffs=0; coeffs<ncoeffs_3b[tripidx]; coeffs++)
    {
        coeff = chimes_3b_params[tripidx][coeffs];
        
        powers[0] = chimes_3b_powers[tripidx][coeffs][mapped_pair_idx[0]];
        powers[1] = chimes_3b_powers[tripidx][coeffs][mapped_pair_idx[1]];
        powers[2] = chimes_3b_powers[tripidx][coeffs][mapped_pair_idx[2]];
        
        energy += coeff * fcut_all * Tn_ij[ powers[0] ] * Tn_ik[ powers[1] ] * Tn_jk[ powers[2] ];    

        deriv[0] = fcut[0] * Tnd_ij[ powers[0] ] + fcutderiv[0] * Tn_ij[ powers[0] ];
        deriv[1] = fcut[1] * Tnd_ik[ powers[1] ] + fcutderiv[1] * Tn_ik[ powers[1] ];
        deriv[2] = fcut[2] * Tnd_jk[ powers[2] ] + fcutderiv[2] * Tn_jk[ powers[2] ];

        force_scalar[0]  = coeff * deriv[0] * fcut_2[0] * Tn_ik[powers[1]]  * Tn_jk[powers[2]] ;
        force_scalar[1]  = coeff * deriv[1] * fcut_2[1] * Tn_ij[powers[0]]  * Tn_jk[powers[2]] ;
        force_scalar[2]  = coeff * deriv[2] * fcut_2[2] * Tn_ij[powers[0]]  * Tn_ik[powers[1]] ;
        
        fscalar_0 = force_scalar[0];
        fscalar_1 = force_scalar[1];
        fscalar_2 = force_scalar[2];
        
        // Accumulate forces/stresses on/from the ij pair
        
        force[0*CHDIM+0] += fscalar_0 * dr[0*CHDIM+0];
        force[0*CHDIM+1] += fscalar_0 * dr[0*CHDIM+1];
        force[0*CHDIM+2] += fscalar_0 * dr[0*CHDIM+2];

        force[1*CHDIM+0] -= fscalar_0 * dr[0*CHDIM+0];
        force[1*CHDIM+1] -= fscalar_0 * dr[0*CHDIM+1];
        force[1*CHDIM+2] -= fscalar_0 * dr[0*CHDIM+2];   

        // dr2_3B looks like a function call, but the optimizer should remove it entirely.
#ifdef USE_DISTANCE_TENSOR
        // New stress code.
        stress[0] -= fscalar_0  * dr2_3B(dr2,0,0,0,0); // xx tensor component
        stress[1] -= fscalar_0  * dr2_3B(dr2,0,0,0,1); // xy tensor component
        stress[2] -= fscalar_0  * dr2_3B(dr2,0,0,0,2); // xz tensor component
        stress[3] -= fscalar_0  * dr2_3B(dr2,0,1,0,1); // yy tensor component
        stress[4] -= fscalar_0  * dr2_3B(dr2,0,1,0,2); // yz tensor component
        stress[5] -= fscalar_0  * dr2_3B(dr2,0,2,0,2); // zz tensor component
        
#else
        stress[0] -= fscalar_0  * dr[0*CHDIM+0] * dr[0*CHDIM+0]; // xx tensor component
        stress[1] -= fscalar_0  * dr[0*CHDIM+0] * dr[0*CHDIM+1]; // xy tensor component
        stress[2] -= fscalar_0  * dr[0*CHDIM+0] * dr[0*CHDIM+2]; // xz tensor component
        stress[3] -= fscalar_0  * dr[0*CHDIM+1] * dr[0*CHDIM+1]; // yy tensor component
        stress[4] -= fscalar_0  * dr[0*CHDIM+1] * dr[0*CHDIM+2]; // yz tensor component
        stress[5] -= fscalar_0  * dr[0*CHDIM+2] * dr[0*CHDIM+2]; // zz tensor component
#endif        
        // Accumulate forces/stresses on/from the ik pair
        
        force[0*CHDIM+0] += fscalar_1 * dr[1*CHDIM+0];
        force[0*CHDIM+1] += fscalar_1 * dr[1*CHDIM+1];
        force[0*CHDIM+2] += fscalar_1 * dr[1*CHDIM+2];

        force[2*CHDIM+0] -= fscalar_1 * dr[1*CHDIM+0];
        force[2*CHDIM+1] -= fscalar_1 * dr[1*CHDIM+1];
        force[2*CHDIM+2] -= fscalar_1 * dr[1*CHDIM+2];   

#ifdef USE_DISTANCE_TENSOR
        stress[0] -= fscalar_1  * dr2_3B(dr2,1,0,1,0); // xx tensor component
        stress[1] -= fscalar_1  * dr2_3B(dr2,1,0,1,1); // xy tensor component
        stress[2] -= fscalar_1  * dr2_3B(dr2,1,0,1,2); // xz tensor component
        stress[3] -= fscalar_1  * dr2_3B(dr2,1,1,1,1); // yy tensor component
        stress[4] -= fscalar_1  * dr2_3B(dr2,1,1,1,2); // yz tensor component
        stress[5] -= fscalar_1  * dr2_3B(dr2,1,2,1,2); // zz tensor component
#else
        stress[0] -= fscalar_1  * dr[1*CHDIM+0] * dr[1*CHDIM+0]; // xx tensor component
        stress[1] -= fscalar_1  * dr[1*CHDIM+0] * dr[1*CHDIM+1]; // xy tensor component
        stress[2] -= fscalar_1  * dr[1*CHDIM+0] * dr[1*CHDIM+2]; // xz tensor component
        stress[3] -= fscalar_1  * dr[1*CHDIM+1] * dr[1*CHDIM+1]; // yy tensor component
        stress[4] -= fscalar_1  * dr[1*CHDIM+1] * dr[1*CHDIM+2]; // yz tensor component
        stress[5] -= fscalar_1  * dr[1*CHDIM+2] * dr[1*CHDIM+2]; // zz tensor component
#endif
        
        // Accumulate forces/stresses on/from the jk pair
        
        force[1*CHDIM+0] += fscalar_2 * dr[2*CHDIM+0];
        force[1*CHDIM+1] += fscalar_2 * dr[2*CHDIM+1];
        force[1*CHDIM+2] += fscalar_2 * dr[2*CHDIM+2];

        force[2*CHDIM+0] -= fscalar_2 * dr[2*CHDIM+0];
        force[2*CHDIM+1] -= fscalar_2 * dr[2*CHDIM+1];
        force[2*CHDIM+2] -= fscalar_2 * dr[2*CHDIM+2];   

#ifdef USE_DISTANCE_TENSOR
        stress[0] -= fscalar_2  * dr2_3B(dr2,2,0,2,0); // xx tensor component
        stress[1] -= fscalar_2  * dr2_3B(dr2,2,0,2,1); // xy tensor component
        stress[2] -= fscalar_2  * dr2_3B(dr2,2,0,2,2); // xz tensor component
        stress[3] -= fscalar_2  * dr2_3B(dr2,2,1,2,1); // yy tensor component
        stress[4] -= fscalar_2  * dr2_3B(dr2,2,1,2,2); // yz tensor component
        stress[5] -= fscalar_2  * dr2_3B(dr2,2,2,2,2); // zz tensor component
#else        
        stress[0] -= fscalar_2  * dr[2*CHDIM+0] * dr[2*CHDIM+0]; // xx tensor component
        stress[1] -= fscalar_2  * dr[2*CHDIM+0] * dr[2*CHDIM+1]; // xy tensor component
        stress[2] -= fscalar_2  * dr[2*CHDIM+0] * dr[2*CHDIM+2]; // xz tensor component
        stress[3] -= fscalar_2  * dr[2*CHDIM+1] * dr[2*CHDIM+1]; // yy tensor component
        stress[4] -= fscalar_2  * dr[2*CHDIM+1] * dr[2*CHDIM+2]; // yz tensor component
        stress[5] -= fscalar_2  * dr[2*CHDIM+2] * dr[2*CHDIM+2]; // zz tensor component
#endif        
    }
    
    force_scalar_in[0] = force_scalar[0];
    force_scalar_in[1] = force_scalar[1];
    force_scalar_in[2] = force_scalar[2];

    return;    
}
#ifdef TABULATION
void chimesFF::compute_3B_tab(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes3BTmp &tmp)
{
	vector<double> dummy_force_scalar(3);
	compute_3B_tab(dx, dr, typ_idxs, force, stress, energy, tmp, dummy_force_scalar);
}
void chimesFF::compute_3B_tab(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes3BTmp &tmp, vector<double> & force_scalar_in)
{
    // auto t0 = chrono::high_resolution_clock::now();
    // Compute 3b (input: 3 atoms or distances, corresponding types... outputs (updates) force, acceleration, energy, stress
    //
    // Input parameters:
    //
    // dx_ij: Scalar (pair distance)
    // dr_ij: 1d-Array (pair distance: [x, y, and z-component])
    // Force: [natoms in interaction set][x,y, and z-component] *note
    // Stress [sxx, sxy, sxz, syy, syz, szz] 
    // Energy: Scalar; energy for interaction set
    // Tmp: Temporary storage for 3-body interactions.
    
    // Assumes atom indices start from zero
    // Assumes distances are atom_2 - atom_1
    //
    // *note: force and dr are packed vectors of coordinates.
    
    const int natoms = 3;                   // Number of atoms in an interaction set
    const int npairs = natoms*(natoms-1)/2; // Number of pairs in an interaction set
    
    // Avoid allocating vector quantities.  Heap memory allocation is slow on the GPU.
    // fixed-length C arrays are allocated on the stack.
    double fcut[npairs] ;
    double fcutderiv[npairs] ;
    double deriv[npairs];

#if DEBUG == 1  
    if ( dr.size() != 9 )
    {
        cout << "Error: dr should have length = 9.  Current length = " << dr.size() << endl ;
        exit(0) ;
    }
#endif

    int type_idx =  typ_idxs[0]*natmtyps*natmtyps + typ_idxs[1]*natmtyps + typ_idxs[2] ;
    int tripidx  = atom_int_trip_map[type_idx];

    if(tripidx < 0)    // Skipping an excluded interaction
        return;
        
    // Check whether cutoffs are within allowed ranges
    vector<int> & mapped_pair_idx = pair_int_trip_map[type_idx] ;

    if (dx[0] >= chimes_3b_cutoff[ tripidx ][1][mapped_pair_idx[0]])    // ij
        return;    
    if (dx[1] >= chimes_3b_cutoff[ tripidx ][1][mapped_pair_idx[1]])    // ik
        return;    
    if (dx[2] >= chimes_3b_cutoff[ tripidx ][1][mapped_pair_idx[2]])    // jk
        return;    
     
    // At this point, all distances are within allowed ranges. We can now proceed to the force/stress/energy calculation

#ifdef USE_DISTANCE_TENSOR  
    // Tensor product of displacement vectors.
    double dr2[CHDIM*CHDIM*npairs*npairs] ;
    init_distance_tensor(dr2, dr, npairs) ;
#endif

    // Look up/interpolate for energy and force scalar .... this can likely be done MUCH more efficiently by integrating force/energy interpolation more completely
    // energy += get_tab_3B(tripidx, trip_params_pair_typs[tripidx][mapped_pair_idx[0]], trip_params_pair_typs[tripidx][mapped_pair_idx[1]], trip_params_pair_typs[tripidx][mapped_pair_idx[2]], dx[0], dx[1], dx[2]); // Function is overloaded. No final argument == this is for an energy calculation.
    double force_scalar[npairs];
    energy += get_tab_3B(tripidx, trip_params_pair_typs[tripidx][mapped_pair_idx[0]], trip_params_pair_typs[tripidx][mapped_pair_idx[1]], trip_params_pair_typs[tripidx][mapped_pair_idx[2]], dx[0], dx[1], dx[2],  force_scalar);   

    // Accumulate forces/stresses on/from the ij pair
    
    force[0*CHDIM+0] += force_scalar[0] * dr[0*CHDIM+0];
    force[0*CHDIM+1] += force_scalar[0] * dr[0*CHDIM+1];
    force[0*CHDIM+2] += force_scalar[0] * dr[0*CHDIM+2];
    
    force[1*CHDIM+0] -= force_scalar[0] * dr[0*CHDIM+0];
    force[1*CHDIM+1] -= force_scalar[0] * dr[0*CHDIM+1];
    force[1*CHDIM+2] -= force_scalar[0] * dr[0*CHDIM+2];   
        // dr2_3B looks like a function call, but the optimizer should remove it entirely.
#ifdef USE_DISTANCE_TENSOR
     // New stress code.
     stress[0] -= force_scalar[0]  * dr2_3B(dr2,0,0,0,0); // xx tensor component
     stress[1] -= force_scalar[0]  * dr2_3B(dr2,0,0,0,1); // xy tensor component
     stress[2] -= force_scalar[0]  * dr2_3B(dr2,0,0,0,2); // xz tensor component
     stress[3] -= force_scalar[0]  * dr2_3B(dr2,0,1,0,1); // yy tensor component
     stress[4] -= force_scalar[0]  * dr2_3B(dr2,0,1,0,2); // yz tensor component
     stress[5] -= force_scalar[0]  * dr2_3B(dr2,0,2,0,2); // zz tensor component
#else
    stress[0] -= force_scalar[0]  * dr[0*CHDIM+0] * dr[0*CHDIM+0]; // xx tensor component
    stress[1] -= force_scalar[0]  * dr[0*CHDIM+0] * dr[0*CHDIM+1]; // xy tensor component
    stress[2] -= force_scalar[0]  * dr[0*CHDIM+0] * dr[0*CHDIM+2]; // xz tensor component
    stress[3] -= force_scalar[0]  * dr[0*CHDIM+1] * dr[0*CHDIM+1]; // yy tensor component
    stress[4] -= force_scalar[0]  * dr[0*CHDIM+1] * dr[0*CHDIM+2]; // yz tensor component
    stress[5] -= force_scalar[0]  * dr[0*CHDIM+2] * dr[0*CHDIM+2]; // zz tensor component
#endif        
    // Accumulate forces/stresses on/from the ik pair
    force[0*CHDIM+0] += force_scalar[1] * dr[1*CHDIM+0];
    force[0*CHDIM+1] += force_scalar[1] * dr[1*CHDIM+1];
    force[0*CHDIM+2] += force_scalar[1] * dr[1*CHDIM+2];
    
    force[2*CHDIM+0] -= force_scalar[1] * dr[1*CHDIM+0];
    force[2*CHDIM+1] -= force_scalar[1] * dr[1*CHDIM+1];
    force[2*CHDIM+2] -= force_scalar[1] * dr[1*CHDIM+2];   
#ifdef USE_DISTANCE_TENSOR
    stress[0] -= force_scalar[1]  * dr2_3B(dr2,1,0,1,0); // xx tensor component
    stress[1] -= force_scalar[1]  * dr2_3B(dr2,1,0,1,1); // xy tensor component
    stress[2] -= force_scalar[1]  * dr2_3B(dr2,1,0,1,2); // xz tensor component
    stress[3] -= force_scalar[1]  * dr2_3B(dr2,1,1,1,1); // yy tensor component
    stress[4] -= force_scalar[1]  * dr2_3B(dr2,1,1,1,2); // yz tensor component
    stress[5] -= force_scalar[1]  * dr2_3B(dr2,1,2,1,2); // zz tensor component
#else
    stress[0] -= force_scalar[1]  * dr[1*CHDIM+0] * dr[1*CHDIM+0]; // xx tensor component
    stress[1] -= force_scalar[1]  * dr[1*CHDIM+0] * dr[1*CHDIM+1]; // xy tensor component
    stress[2] -= force_scalar[1]  * dr[1*CHDIM+0] * dr[1*CHDIM+2]; // xz tensor component
    stress[3] -= force_scalar[1]  * dr[1*CHDIM+1] * dr[1*CHDIM+1]; // yy tensor component
    stress[4] -= force_scalar[1]  * dr[1*CHDIM+1] * dr[1*CHDIM+2]; // yz tensor component
    stress[5] -= force_scalar[1]  * dr[1*CHDIM+2] * dr[1*CHDIM+2]; // zz tensor component
#endif
        
    // Accumulate forces/stresses on/from the jk pair
    force[1*CHDIM+0] += force_scalar[2] * dr[2*CHDIM+0];
    force[1*CHDIM+1] += force_scalar[2] * dr[2*CHDIM+1];
    force[1*CHDIM+2] += force_scalar[2] * dr[2*CHDIM+2];

    force[2*CHDIM+0] -= force_scalar[2] * dr[2*CHDIM+0];
    force[2*CHDIM+1] -= force_scalar[2] * dr[2*CHDIM+1];
    force[2*CHDIM+2] -= force_scalar[2] * dr[2*CHDIM+2];   
    
#ifdef USE_DISTANCE_TENSOR
    stress[0] -= force_scalar[2]  * dr2_3B(dr2,2,0,2,0); // xx tensor component
    stress[1] -= force_scalar[2]  * dr2_3B(dr2,2,0,2,1); // xy tensor component
    stress[2] -= force_scalar[2]  * dr2_3B(dr2,2,0,2,2); // xz tensor component
    stress[3] -= force_scalar[2]  * dr2_3B(dr2,2,1,2,1); // yy tensor component
    stress[4] -= force_scalar[2]  * dr2_3B(dr2,2,1,2,2); // yz tensor component
    stress[5] -= force_scalar[2]  * dr2_3B(dr2,2,2,2,2); // zz tensor component
#else        
    stress[0] -= force_scalar[2]  * dr[2*CHDIM+0] * dr[2*CHDIM+0]; // xx tensor component
    stress[1] -= force_scalar[2]  * dr[2*CHDIM+0] * dr[2*CHDIM+1]; // xy tensor component
    stress[2] -= force_scalar[2]  * dr[2*CHDIM+0] * dr[2*CHDIM+2]; // xz tensor component
    stress[3] -= force_scalar[2]  * dr[2*CHDIM+1] * dr[2*CHDIM+1]; // yy tensor component
    stress[4] -= force_scalar[2]  * dr[2*CHDIM+1] * dr[2*CHDIM+2]; // yz tensor component
    stress[5] -= force_scalar[2]  * dr[2*CHDIM+2] * dr[2*CHDIM+2]; // zz tensor component
#endif    
    force_scalar_in[0] = force_scalar[0];
    force_scalar_in[1] = force_scalar[1];
    force_scalar_in[2] = force_scalar[2];
    // auto t3 = chrono::high_resolution_clock::now();
    // cout << chrono::duration_cast<chrono::nanoseconds>(t1-t0).count() << " before \n";
    // cout << chrono::duration_cast<chrono::nanoseconds>(t2-t1).count() << " during \n";
    // cout << chrono::duration_cast<chrono::nanoseconds>(t3-t2).count() << " after  \n";
    return;    
}

// Comparator for sorting the vector of pairs
bool custom_comparator(const pair<string, double>& a, const pair<string, double>& b) 
{
    if (a.first == b.first) // If the pair_types are the same, sort by pair_dist in descending order        
        return a.second > b.second;

    return a.first < b.first; // Otherwise, sort by pair_type in ascending order
}   

// Linear interpolation function
double linearInterpolate(double x, double x0, double x1, double f0, double f1) 
{
    return f0 * (x1 - x) / (x1 - x0) + f1 * (x - x0) / (x1 - x0);
}

// Cubic interpolation helper functions using Catmull-Rom splines
double cubicInterpolate(double p0, double p1, double p2, double p3, double x) 
{
    return p1 + 0.5 * x * (p2 - p0 + x * (2 * p0 - 5 * p1 + 4 * p2 - p3 + x * (3 * (p1 - p2) + p3 - p0)));
}

double bicubicInterpolate(const vector<double>& p, double x, double y) 
{
    static double arr[4]; // Fixed-size array
    
    for (size_t i = 0; i < 4; ++i) 
    {
        arr[i] = cubicInterpolate(p[i * 4 + 0], p[i * 4 + 1], p[i * 4 + 2], p[i * 4 + 3], x);
        }
    return cubicInterpolate(arr[0], arr[1], arr[2], arr[3], y);
}

double tricubicInterpolate(const array<double, 64>& p, double x, double y, double z)
{
    static double arr[4]; // Fixed-size array
    
    for (size_t i = 0; i < 4; ++i) 
        arr[i] = bicubicInterpolate(vector<double>(p.begin() + i * 16, p.begin() + (i + 1) * 16), x, y);
    
    return cubicInterpolate(arr[0], arr[1], arr[2], arr[3], z);
}

// Perform the tricubic interpolation
vector<double> chimesFF::interpolateTricubic(int tripidx, double rij, double rik, double rjk,const vector<double>& y, const vector<double>& y1, const vector<double>& y2, const vector<double>& y3) {
    // Use a reference to make it quicker

    // auto t0 = chrono::high_resolution_clock::now();
    const auto& tab_rij = tab_rij_3B[tripidx];
    const auto& tab_rik = tab_rik_3B[tripidx];
    const auto& tab_rjk = tab_rjk_3B[tripidx];

    // The size before the second column resest
    int size_ik = static_cast<int>(cbrt(tab_rik.size()));  // The total number of rows before the second column changes
    int size_ij = size_ik * size_ik; // Number of rows before the first column changes
    double dr = 1/(tab_rjk[size_ij + size_ik + 1] - tab_rjk[0]); // only works for constant length vectors

    // find the first occurance of the ij, ik jk, distance
    // This method is better for non-even spacing but more annoying for different element types
    // int i = std::lower_bound((*tab_rjk_3B_ptr).begin(), (*tab_rjk_3B_ptr).begin() + size_ik, rij) - (*tab_rjk_3B_ptr).begin() -1;  
    // int j = std::lower_bound((*tab_rjk_3B_ptr).begin(), (*tab_rjk_3B_ptr).begin() + size_ik, rik) - (*tab_rjk_3B_ptr).begin() -1;
    // int k = std::lower_bound((*tab_rjk_3B_ptr).begin(), (*tab_rjk_3B_ptr).begin() + size_ik, rjk) - (*tab_rjk_3B_ptr).begin() -1;

    // Compute indices with the closed form solution
    int i = static_cast<int>((rij - tab_rij[0]) * dr);
    int j = static_cast<int>((rik - tab_rik[0]) * dr);
    int k = static_cast<int>((rjk - tab_rjk[0]) * dr);

    i = max(1, i);
    j = max(1, j);
    k = max(1, k);
    array<double, 64> values{}, values1{}, values2{}, values3{};
    // auto t1 = chrono::high_resolution_clock::now();

    for (int di = -1; di <= 2; ++di) {
        for (int dj = -1; dj <= 2; ++dj) {
            for (int dk = -1; dk <= 2; ++dk) {
                int temp_i = i + di;
                int temp_j = j + dj;
                int temp_k = k + dk;

                if (temp_i < size_ik && temp_j < size_ik && temp_k < size_ik) {  // applies outer cutoff
                    int index = size_ij * temp_i + size_ik * temp_j + temp_k;
                    int idx = (di + 1) * 16 + (dj + 1) * 4 + (dk + 1);
                    values[idx] = y[index];
                    values1[idx] = y1[index];
                    values2[idx] = y2[index];
                    values3[idx] = y3[index];
                }
            }
        }
    }
    // auto t2 = chrono::high_resolution_clock::now();

    // these are the fraction of between the previous and next index
    double xi = (rij - tab_rij[i * size_ij + j * size_ik + k]) * dr;
    double yi = (rik - tab_rik[j * size_ik + k]) * dr;
    double zi = (rjk - tab_rjk[k]) * dr;
    // Return vector of the results
    // auto t3 = chrono::high_resolution_clock::now();

    // cout << chrono::duration_cast<chrono::nanoseconds>(t1-t0).count() << " " << chrono::duration_cast<chrono::nanoseconds>(t2-t1).count() << " "<< chrono::duration_cast<chrono::nanoseconds>(t3-t2).count()<< " " << chrono::duration_cast<chrono::nanoseconds>(t4-t3).count() << " " <<rij<<" " <<rik<<" " <<rjk<<  endl;
    // cout << chrono::duration_cast<chrono::nanoseconds>(t2-t1).count() << " loop \n";
    // cout << chrono::duration_cast<chrono::nanoseconds>(t3-t2).count() << " before int \n";
    // cout << chrono::duration_cast<chrono::nanoseconds>(t4-t3).count() << " int \n";
    return {
        tricubicInterpolate(values, zi, yi, xi),
        tricubicInterpolate(values1, zi, yi, xi),
        tricubicInterpolate(values2, zi, yi, xi),
        tricubicInterpolate(values3, zi, yi, xi)
    };;
}

// Generic version

double chimesFF::get_tab_3B(int tripidx, const string& pairtyp_ij, const string& pairtyp_ik, const string& pairtyp_jk, double rij, double rik, double rjk, double (&force_scalar)[3]) 
{
    // 1. Create a structure that holds the type, the distance, AND the original index
    struct PairInfo {
        string type;
        double dist;
        int original_idx;
    };

    array<PairInfo, 3> pairs = {{
        {pairtyp_ij, rij, 0},
        {pairtyp_ik, rik, 1},
        {pairtyp_jk, rjk, 2}
    }};

    // 2. Sort the pairs (using your custom comparator logic)
    // Example: sorting alphabetically by pair type string
    std::sort(pairs.begin(), pairs.end(), [](const PairInfo& a, const PairInfo& b) {
        return a.type < b.type; 
    });

    // 3. Perform interpolation using the SORTED distances
    auto results = interpolateTricubic(tripidx, 
                                      pairs[0].dist, 
                                      pairs[1].dist, 
                                      pairs[2].dist, 
                                      tab_e_3B[tripidx], 
                                      tab_f_ij_3B[tripidx], 
                                      tab_f_ik_3B[tripidx], 
                                      tab_f_jk_3B[tripidx]);

    // 4. Map the derivatives back to the PHYSICAL indices
    // results[1] is dE/d(pairs[0].dist), results[2] is dE/d(pairs[1].dist), etc.
    force_scalar[pairs[0].original_idx] = results[1];
    force_scalar[pairs[1].original_idx] = results[2];
    force_scalar[pairs[2].original_idx] = results[3];

    return results[0]; // output energy
}
// energy version
// double chimesFF::get_tab_3B(int tripidx, string pairtyp_ij, string pairtyp_ik, string pairtyp_jk, double rij, double rik, double rjk, double (&force_scalar)[3])
// {  
//     // double dummy[3];
//     return get_tab_3B_general(tripidx, pairtyp_ij, pairtyp_ik, pairtyp_jk, rij, rik, rjk, true, force_scalar); 
// }

#endif



void chimesFF::compute_4B(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes4BTmp &tmp)
{              
        vector<double> dummy_force_scalar(6);
    #ifdef FINGERPRINT
        vector<vector<double>> dummy_clusters_4b;
        bool dummy_fingerprint;
    #endif
        compute_4B(dx, dr, typ_idxs, force, stress, energy, tmp, dummy_force_scalar
                    #ifdef FINGERPRINT
                        , dummy_clusters_4b, dummy_fingerprint
                    #endif
                    );                                                               
}
void chimesFF::compute_4B(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes4BTmp &tmp, vector<double> & force_scalar_in
                            #ifdef FINGERPRINT
                                , vector<vector<double>> & clusters_4b, bool fingerprint
                            #endif
                            )
{
    // Compute 3b (input: 3 atoms or distances, corresponding types... outputs (updates) force, acceleration, energy, stress
    //
    // Input parameters:
    //
    // dx_ij: Scalar (pair distance)
    // dr_ij: 1d-Array (pair distance: [x, y, and z-component])
    // Force: [natoms in interaction set][x,y, and z-component] *note
    // Stress [sxx, sxy, sxz, syy, syz, szz]
    // Energy: Scalar; energy for interaction set
    // Tmp: Structure containing temporary data.
    // Assumes atom indices start from zero
    // Assumes distances are atom_2 - atom_1
    //
    // *note: force and dr are packed vectors of coordinates.

    const int natoms = 4;                     // Number of atoms in an interaction set
    const int npairs = natoms*(natoms-1)/2;    // Number of pairs in an interaction set


    double fcut[npairs] ;
    double fcutderiv[npairs] ;
    double deriv[npairs] ;
    

#if DEBUG == 1  
    if ( force.size() != CHDIM * natoms ) {
        cout << "Error: force vector had incorrect dimension of " << force.size() << endl ;
        exit(1) ;
    }
#endif      

    vector<double> &Tn_ij   = tmp.Tn_ij ;
    vector<double> &Tn_ik   = tmp.Tn_ik ;
    vector<double> &Tn_il   = tmp.Tn_il ;
    vector<double> &Tn_jk   = tmp.Tn_jk ;
    vector<double> &Tn_jl   = tmp.Tn_jl ;
    vector<double> &Tn_kl   = tmp.Tn_kl ;        
                                          
    vector<double> &Tnd_ij  = tmp.Tnd_ij ;
    vector<double> &Tnd_ik  = tmp.Tnd_ik ;
    vector<double> &Tnd_il  = tmp.Tnd_il ;  
    vector<double> &Tnd_jk  = tmp.Tnd_jk ;
    vector<double> &Tnd_jl  = tmp.Tnd_jl ;
    vector<double> &Tnd_kl  = tmp.Tnd_kl ;            

    int idx = typ_idxs[0]*natmtyps*natmtyps*natmtyps
        + typ_idxs[1]*natmtyps*natmtyps + typ_idxs[2]*natmtyps + typ_idxs[3] ;

    int quadidx = atom_int_quad_map[idx] ;

    if(quadidx < 0)    // Skipping an excluded interaction
        return;

    vector<int> & mapped_pair_idx = pair_int_quad_map[idx] ;

    // Check whether cutoffs are within allowed ranges
/*
    for(int i=0; i<npairs; i++)
        if (dx[i] >= chimes_4b_cutoff[ quadidx ][1][mapped_pair_idx[i]])
            return;    
*/
    // These speed up fcut calculations by a LOT
     double cutoff_0  = chimes_4b_cutoff[ quadidx ][1][mapped_pair_idx[0]];
     double cutoff_00 = chimes_4b_cutoff[ quadidx ][0][mapped_pair_idx[0]];
    if (dx[0] >= cutoff_0)    // ij
        return;    
     double cutoff_1  = chimes_4b_cutoff[ quadidx ][1][mapped_pair_idx[1]];
     double cutoff_01 = chimes_4b_cutoff[ quadidx ][0][mapped_pair_idx[1]];
    if (dx[1] >= cutoff_1)    // ik
        return;    
     double cutoff_2  = chimes_4b_cutoff[ quadidx ][1][mapped_pair_idx[2]];
     double cutoff_02 = chimes_4b_cutoff[ quadidx ][0][mapped_pair_idx[2]];
    if (dx[2] >= cutoff_2)    // il
        return;
     double cutoff_3  = chimes_4b_cutoff[ quadidx ][1][mapped_pair_idx[3]];
     double cutoff_03 = chimes_4b_cutoff[ quadidx ][0][mapped_pair_idx[3]];
    if (dx[3] >= cutoff_3)    // jk
        return;    
     double cutoff_4  = chimes_4b_cutoff[ quadidx ][1][mapped_pair_idx[4]];
     double cutoff_04 = chimes_4b_cutoff[ quadidx ][0][mapped_pair_idx[4]];
    if (dx[4] >= cutoff_4)    // jl
        return;    
     double cutoff_5  = chimes_4b_cutoff[ quadidx ][1][mapped_pair_idx[5]];
     double cutoff_05 = chimes_4b_cutoff[ quadidx ][0][mapped_pair_idx[5]];
    if (dx[5] >= cutoff_5)    // kl
        return;


#ifdef FINGERPRINT
    if (fingerprint) {
        // Fastest version - construct in-place with emplace_back
        clusters_4b.emplace_back(std::initializer_list<double>{
            dx[0], dx[1], dx[2], dx[3], dx[4], dx[5],  // Assuming dx contains 4 distances
            static_cast<double>(typ_idxs[0]),
            static_cast<double>(typ_idxs[1]),
            static_cast<double>(typ_idxs[2]),
            static_cast<double>(typ_idxs[3])
    });}
#endif
    // At this point, all distances are within allowed ranges. We can now proceed to the force/stress/energy calculation
    

    int pair_type_1 = atom_int_pair_map[ typ_idxs[0]*natmtyps + typ_idxs[1] ];
    int pair_type_2 = atom_int_pair_map[ typ_idxs[0]*natmtyps + typ_idxs[2] ];
    int pair_type_3 = atom_int_pair_map[ typ_idxs[0]*natmtyps + typ_idxs[3] ];
    int pair_type_4 = atom_int_pair_map[ typ_idxs[1]*natmtyps + typ_idxs[2] ];
    int pair_type_5 = atom_int_pair_map[ typ_idxs[1]*natmtyps + typ_idxs[3] ];
    int pair_type_6 = atom_int_pair_map[ typ_idxs[2]*natmtyps + typ_idxs[3] ];
    int order       = poly_orders[2];    

    // Set up the polynomials
    
    set_cheby_polys(Tn_ij, Tnd_ij, dx[0], morse_var[pair_type_1], cutoff_00, cutoff_0, order);
    set_cheby_polys(Tn_ik, Tnd_ik, dx[1], morse_var[pair_type_2], cutoff_01, cutoff_1, order);
    set_cheby_polys(Tn_il, Tnd_il, dx[2], morse_var[pair_type_3], cutoff_02, cutoff_2, order);
    set_cheby_polys(Tn_jk, Tnd_jk, dx[3], morse_var[pair_type_4], cutoff_03, cutoff_3, order);
    set_cheby_polys(Tn_jl, Tnd_jl, dx[4], morse_var[pair_type_5], cutoff_04, cutoff_4, order);
    set_cheby_polys(Tn_kl, Tnd_kl, dx[5], morse_var[pair_type_6], cutoff_05, cutoff_5, order);    
    
#ifdef USE_DISTANCE_TENSOR  
    // Tensor product of displacement vectors.
    double dr2[CHDIM*CHDIM*npairs*npairs] ;
    init_distance_tensor(dr2, dr, npairs) ;
#endif
    
    
    // Set up the smoothing functions
/*
    for (int i=0; i<npairs; i++)    
        get_fcut(dx[i], chimes_4b_cutoff[quadidx][1][mapped_pair_idx[i]], fcut[i], fcutderiv[i]);
*/

    get_fcut(dx[0], cutoff_0, fcut[0], fcutderiv[0]);
    get_fcut(dx[1], cutoff_1, fcut[1], fcutderiv[1]);
    get_fcut(dx[2], cutoff_2, fcut[2], fcutderiv[2]);
    get_fcut(dx[3], cutoff_3, fcut[3], fcutderiv[3]);
    get_fcut(dx[4], cutoff_4, fcut[4], fcutderiv[4]);
    get_fcut(dx[5], cutoff_5, fcut[5], fcutderiv[5]);

    // Product of all 6 fcuts.
    double fcut_all = fcut[0] * fcut[1] * fcut[2] * fcut[3] * fcut[4] * fcut[5]  ;

    // Product of 5 fcuts divided by dx.
    double fcut_5[npairs] ;
    fcut_5[0] = fcut[1] * fcut[2] * fcut[3] * fcut[4] * fcut[5] / dx[0] ;
    fcut_5[1] = fcut[0] * fcut[2] * fcut[3] * fcut[4] * fcut[5] / dx[1] ;
    fcut_5[2] = fcut[0] * fcut[1] * fcut[3] * fcut[4] * fcut[5] / dx[2] ;
    fcut_5[3] = fcut[0] * fcut[1] * fcut[2] * fcut[4] * fcut[5] / dx[3] ;
    fcut_5[4] = fcut[0] * fcut[1] * fcut[2] * fcut[3] * fcut[5] / dx[4] ;
    fcut_5[5] = fcut[0] * fcut[1] * fcut[2] * fcut[3] * fcut[4] / dx[5] ;
    
    // Start the force/stress/energy calculation

    double coeff;
    int powers[npairs] ;
    double force_scalar[npairs] ;

     double fscalar_0 = force_scalar[0];
     double fscalar_1 = force_scalar[1];
     double fscalar_2 = force_scalar[2];    
     double fscalar_3 = force_scalar[3];
     double fscalar_4 = force_scalar[4];
     double fscalar_5 = force_scalar[5];      

    for(int coeffs=0; coeffs<ncoeffs_4b[quadidx]; coeffs++)
    {
        coeff = chimes_4b_params[quadidx][coeffs];
        
        for (int i=0; i<npairs; i++)
            powers[i] = chimes_4b_powers[quadidx][coeffs][mapped_pair_idx[i]];

        double Tn_ij_ik_il =  Tn_ij[ powers[0] ] * Tn_ik[ powers[1] ] * Tn_il[ powers[2] ] ;
        double Tn_jk_jl    =  Tn_jk[ powers[3] ] * Tn_jl[ powers[4] ] ;
        double Tn_kl_5     =  Tn_kl[ powers[5] ] ;

        energy += coeff * fcut_all * Tn_ij_ik_il * Tn_jk_jl * Tn_kl_5 ;        

        deriv[0] = fcut[0] * Tnd_ij[ powers[0] ] + fcutderiv[0] * Tn_ij[ powers[0] ];
        deriv[1] = fcut[1] * Tnd_ik[ powers[1] ] + fcutderiv[1] * Tn_ik[ powers[1] ];
        deriv[2] = fcut[2] * Tnd_il[ powers[2] ] + fcutderiv[2] * Tn_il[ powers[2] ];
        deriv[3] = fcut[3] * Tnd_jk[ powers[3] ] + fcutderiv[3] * Tn_jk[ powers[3] ];
        deriv[4] = fcut[4] * Tnd_jl[ powers[4] ] + fcutderiv[4] * Tn_jl[ powers[4] ];
        deriv[5] = fcut[5] * Tnd_kl[ powers[5] ] + fcutderiv[5] * Tn_kl[ powers[5] ];        

        force_scalar[0]  = coeff * deriv[0] * fcut_5[0] * Tn_ik[powers[1]]  * Tn_il[powers[2]] * Tn_jk_jl * Tn_kl_5 ;
        force_scalar[1]  = coeff * deriv[1] * fcut_5[1] * Tn_ij[powers[0]]  * Tn_il[powers[2]] * Tn_jk_jl * Tn_kl_5 ;
        force_scalar[2]  = coeff * deriv[2] * fcut_5[2] * Tn_ij[powers[0]]  * Tn_ik[powers[1]] * Tn_jk_jl * Tn_kl_5 ;
        force_scalar[3]  = coeff * deriv[3] * fcut_5[3] * Tn_ij_ik_il  * Tn_jl[powers[4]] * Tn_kl_5 ;
        force_scalar[4]  = coeff * deriv[4] * fcut_5[4] * Tn_ij_ik_il  * Tn_jk[powers[3]] * Tn_kl_5 ;
        force_scalar[5]  = coeff * deriv[5] * fcut_5[5] * Tn_ij_ik_il * Tn_jk_jl ;
	
        fscalar_0 = force_scalar[0];
        fscalar_1 = force_scalar[1];
        fscalar_2 = force_scalar[2];
        fscalar_3 = force_scalar[3];
        fscalar_4 = force_scalar[4];
        fscalar_5 = force_scalar[5];

        // Accumulate forces/stresses on/from the ij pair
        
        force[0*CHDIM+0] += fscalar_0 * dr[0*CHDIM+0];
        force[0*CHDIM+1] += fscalar_0 * dr[0*CHDIM+1];
        force[0*CHDIM+2] += fscalar_0 * dr[0*CHDIM+2];

        force[1*CHDIM+0] -= fscalar_0 * dr[0*CHDIM+0];
        force[1*CHDIM+1] -= fscalar_0 * dr[0*CHDIM+1];
        force[1*CHDIM+2] -= fscalar_0 * dr[0*CHDIM+2];   

#ifdef USE_DISTANCE_TENSOR      
        stress[0] -= fscalar_0  * dr2_4B(dr2,0,0,0,0); // xx tensor component
        stress[1] -= fscalar_0  * dr2_4B(dr2,0,0,0,1); // xy tensor component
        stress[2] -= fscalar_0  * dr2_4B(dr2,0,0,0,2); // xz tensor component
        stress[3] -= fscalar_0  * dr2_4B(dr2,0,1,0,1); // yy tensor component
        stress[4] -= fscalar_0  * dr2_4B(dr2,0,1,0,2); // yz tensor component
        stress[5] -= fscalar_0  * dr2_4B(dr2,0,2,0,2); // zz tensor component
#else
        stress[0] -= fscalar_0  * dr[0*CHDIM+0] * dr[0*CHDIM+0]; // xx tensor component
        stress[1] -= fscalar_0  * dr[0*CHDIM+0] * dr[0*CHDIM+1]; // xy tensor component
        stress[2] -= fscalar_0  * dr[0*CHDIM+0] * dr[0*CHDIM+2]; // xz tensor component
        stress[3] -= fscalar_0  * dr[0*CHDIM+1] * dr[0*CHDIM+1]; // yy tensor component
        stress[4] -= fscalar_0  * dr[0*CHDIM+1] * dr[0*CHDIM+2]; // yz tensor component
        stress[5] -= fscalar_0  * dr[0*CHDIM+2] * dr[0*CHDIM+2]; // zz tensor component
#endif      
        
        // Accumulate forces/stresses on/from the ik pair

        force[0*CHDIM+0] += fscalar_1 * dr[1*CHDIM+0];
        force[0*CHDIM+1] += fscalar_1 * dr[1*CHDIM+1];
        force[0*CHDIM+2] += fscalar_1 * dr[1*CHDIM+2];
        force[2*CHDIM+0] -= fscalar_1 * dr[1*CHDIM+0];
        force[2*CHDIM+1] -= fscalar_1 * dr[1*CHDIM+1];
        force[2*CHDIM+2] -= fscalar_1 * dr[1*CHDIM+2];   

#if USE_DISTANCE_TENSOR     
        stress[0] -= fscalar_1  * dr2_4B(dr2,1,0,1,0); // xx tensor component
        stress[1] -= fscalar_1  * dr2_4B(dr2,1,0,1,1); // xy tensor component
        stress[2] -= fscalar_1  * dr2_4B(dr2,1,0,1,2); // xz tensor component
        stress[3] -= fscalar_1  * dr2_4B(dr2,1,1,1,1); // yy tensor component
        stress[4] -= fscalar_1  * dr2_4B(dr2,1,1,1,2); // yz tensor component
        stress[5] -= fscalar_1  * dr2_4B(dr2,1,2,1,2); // zz tensor component
#else        
        stress[0] -= fscalar_1  * dr[1*CHDIM+0] * dr[1*CHDIM+0]; // xx tensor component
        stress[1] -= fscalar_1  * dr[1*CHDIM+0] * dr[1*CHDIM+1]; // xy tensor component
        stress[2] -= fscalar_1  * dr[1*CHDIM+0] * dr[1*CHDIM+2]; // xz tensor component
        stress[3] -= fscalar_1  * dr[1*CHDIM+1] * dr[1*CHDIM+1]; // yy tensor component
        stress[4] -= fscalar_1  * dr[1*CHDIM+1] * dr[1*CHDIM+2]; // yz tensor component
        stress[5] -= fscalar_1  * dr[1*CHDIM+2] * dr[1*CHDIM+2]; // zz tensor component
#endif      
        // Accumulate forces/stresses on/from the il pair

        force[0*CHDIM+0] += fscalar_2 * dr[2*CHDIM+0];
        force[0*CHDIM+1] += fscalar_2 * dr[2*CHDIM+1];
        force[0*CHDIM+2] += fscalar_2 * dr[2*CHDIM+2];
        force[3*CHDIM+0] -= fscalar_2 * dr[2*CHDIM+0];
        force[3*CHDIM+1] -= fscalar_2 * dr[2*CHDIM+1];
        force[3*CHDIM+2] -= fscalar_2 * dr[2*CHDIM+2];   

#ifdef USE_DISTANCE_TENSOR        
        stress[0] -= fscalar_2  * dr2_4B(dr2,2,0,2,0); // xx tensor component
        stress[1] -= fscalar_2  * dr2_4B(dr2,2,0,2,1); // xy tensor component
        stress[2] -= fscalar_2  * dr2_4B(dr2,2,0,2,2); // xz tensor component
        stress[3] -= fscalar_2  * dr2_4B(dr2,2,1,2,1); // yy tensor component
        stress[4] -= fscalar_2  * dr2_4B(dr2,2,1,2,2); // yz tensor component
        stress[5] -= fscalar_2  * dr2_4B(dr2,2,2,2,2); // zz tensor component           
#else       
        stress[0] -= fscalar_2  * dr[2*CHDIM+0] * dr[2*CHDIM+0]; // xx tensor component
        stress[1] -= fscalar_2  * dr[2*CHDIM+0] * dr[2*CHDIM+1]; // xy tensor component
        stress[2] -= fscalar_2  * dr[2*CHDIM+0] * dr[2*CHDIM+2]; // xz tensor component
        stress[3] -= fscalar_2  * dr[2*CHDIM+1] * dr[2*CHDIM+1]; // yy tensor component
        stress[4] -= fscalar_2  * dr[2*CHDIM+1] * dr[2*CHDIM+2]; // yz tensor component
        stress[5] -= fscalar_2  * dr[2*CHDIM+2] * dr[2*CHDIM+2]; // zz tensor component           
#endif

        // Accumulate forces/stresses on/from the jk pair
        
        force[1*CHDIM+0] += fscalar_3 * dr[3*CHDIM+0];
        force[1*CHDIM+1] += fscalar_3 * dr[3*CHDIM+1];
        force[1*CHDIM+2] += fscalar_3 * dr[3*CHDIM+2];

        force[2*CHDIM+0] -= fscalar_3 * dr[3*CHDIM+0];
        force[2*CHDIM+1] -= fscalar_3 * dr[3*CHDIM+1];
        force[2*CHDIM+2] -= fscalar_3 * dr[3*CHDIM+2];   

#ifdef USE_DISTANCE_TENSOR      
        stress[0] -= fscalar_3  * dr2_4B(dr2,3,0,3,0); // xx tensor component
        stress[1] -= fscalar_3  * dr2_4B(dr2,3,0,3,1); // xy tensor component
        stress[2] -= fscalar_3  * dr2_4B(dr2,3,0,3,2); // xz tensor component
        stress[3] -= fscalar_3  * dr2_4B(dr2,3,1,3,1); // yy tensor component
        stress[4] -= fscalar_3  * dr2_4B(dr2,3,1,3,2); // yz tensor component
        stress[5] -= fscalar_3  * dr2_4B(dr2,3,2,3,2); // zz tensor component
#else
        stress[0] -= fscalar_3  * dr[3*CHDIM+0] * dr[3*CHDIM+0]; // xx tensor component
        stress[1] -= fscalar_3  * dr[3*CHDIM+0] * dr[3*CHDIM+1]; // xy tensor component
        stress[2] -= fscalar_3  * dr[3*CHDIM+0] * dr[3*CHDIM+2]; // xz tensor component
        stress[3] -= fscalar_3  * dr[3*CHDIM+1] * dr[3*CHDIM+1]; // yy tensor component
        stress[4] -= fscalar_3  * dr[3*CHDIM+1] * dr[3*CHDIM+2]; // yz tensor component
        stress[5] -= fscalar_3  * dr[3*CHDIM+2] * dr[3*CHDIM+2]; // zz tensor component
#endif
        
        // Accumulate forces/stresses on/from the jl pair
        
        force[1*CHDIM+0] += fscalar_4 * dr[4*CHDIM+0];
        force[1*CHDIM+1] += fscalar_4 * dr[4*CHDIM+1];
        force[1*CHDIM+2] += fscalar_4 * dr[4*CHDIM+2];

        force[3*CHDIM+0] -= fscalar_4 * dr[4*CHDIM+0];
        force[3*CHDIM+1] -= fscalar_4 * dr[4*CHDIM+1];
        force[3*CHDIM+2] -= fscalar_4 * dr[4*CHDIM+2];     

#ifdef USE_DISTANCE_TENSOR      
        stress[0] -= fscalar_4  * dr2_4B(dr2,4,0,4,0); // xx tensor component
        stress[1] -= fscalar_4  * dr2_4B(dr2,4,0,4,1); // xy tensor component
        stress[2] -= fscalar_4  * dr2_4B(dr2,4,0,4,2); // xz tensor component
        stress[3] -= fscalar_4  * dr2_4B(dr2,4,1,4,1); // yy tensor component
        stress[4] -= fscalar_4  * dr2_4B(dr2,4,1,4,2); // yz tensor component
        stress[5] -= fscalar_4  * dr2_4B(dr2,4,2,4,2); // zz tensor component
#else       
        stress[0] -= fscalar_4  * dr[4*CHDIM+0] * dr[4*CHDIM+0]; // xx tensor component
        stress[1] -= fscalar_4  * dr[4*CHDIM+0] * dr[4*CHDIM+1]; // xy tensor component
        stress[2] -= fscalar_4  * dr[4*CHDIM+0] * dr[4*CHDIM+2]; // xz tensor component
        stress[3] -= fscalar_4  * dr[4*CHDIM+1] * dr[4*CHDIM+1]; // yy tensor component
        stress[4] -= fscalar_4  * dr[4*CHDIM+1] * dr[4*CHDIM+2]; // yz tensor component
        stress[5] -= fscalar_4  * dr[4*CHDIM+2] * dr[4*CHDIM+2]; // zz tensor component
#endif      
        // Accumulate forces/stresses on/from the kl pair
        force[2*CHDIM+0] += fscalar_5 * dr[5*CHDIM+0];
        force[2*CHDIM+1] += fscalar_5 * dr[5*CHDIM+1];
        force[2*CHDIM+2] += fscalar_5 * dr[5*CHDIM+2];
        force[3*CHDIM+0] -= fscalar_5 * dr[5*CHDIM+0];
        force[3*CHDIM+1] -= fscalar_5 * dr[5*CHDIM+1];
        force[3*CHDIM+2] -= fscalar_5 * dr[5*CHDIM+2];     

#ifdef USE_DISTANCE_TENSOR
        stress[0] -= fscalar_5  * dr2_4B(dr2,5,0,5,0); // xx tensor component
        stress[1] -= fscalar_5  * dr2_4B(dr2,5,0,5,1); // xy tensor component
        stress[2] -= fscalar_5  * dr2_4B(dr2,5,0,5,2); // xz tensor component
        stress[3] -= fscalar_5  * dr2_4B(dr2,5,1,5,1); // yy tensor component
        stress[4] -= fscalar_5  * dr2_4B(dr2,5,1,5,2); // yz tensor component
        stress[5] -= fscalar_5  * dr2_4B(dr2,5,2,5,2); // zz tensor component
#else       
        stress[0] -= fscalar_5  * dr[5*CHDIM+0] * dr[5*CHDIM+0]; // xx tensor component
        stress[1] -= fscalar_5  * dr[5*CHDIM+0] * dr[5*CHDIM+1]; // xy tensor component
        stress[2] -= fscalar_5  * dr[5*CHDIM+0] * dr[5*CHDIM+2]; // xz tensor component
        stress[3] -= fscalar_5  * dr[5*CHDIM+1] * dr[5*CHDIM+1]; // yy tensor component
        stress[4] -= fscalar_5  * dr[5*CHDIM+1] * dr[5*CHDIM+2]; // yz tensor component
        stress[5] -= fscalar_5  * dr[5*CHDIM+2] * dr[5*CHDIM+2]; // zz tensor component
#endif      
    }
    
	force_scalar_in[0] = force_scalar[0];
	force_scalar_in[1] = force_scalar[1];
	force_scalar_in[2] = force_scalar[2];
	force_scalar_in[3] = force_scalar[3];
	force_scalar_in[4] = force_scalar[4];
	force_scalar_in[5] = force_scalar[5];

    return;
}

void chimesFF::get_cutoff_2B(vector<vector<double> >  & cutoff_2b)
{
    int dim = chimes_2b_cutoff.size();
    
    cutoff_2b.resize(dim);
    
    for (int i=0; i<dim; i++)
    {
        cutoff_2b[i].resize(0);
        
        for (int j=0; j<chimes_2b_cutoff[i].size(); j++)
        
            cutoff_2b[i].push_back(chimes_2b_cutoff[i][j]);
    }
}

double chimesFF::max_cutoff(int ntypes, vector<vector<vector<double> > > & cutoff_list)
{
    double max = cutoff_list[0][1][0]; 
    
    for (int i=0; i<ntypes; i++)
        for (int j=0; j<cutoff_list[i][1].size(); j++)
            if (cutoff_list[i][1][j] > max)
                max = cutoff_list[i][1][j];

    return max;

}

double chimesFF::max_cutoff_2B(bool silent)
{
    double max = chimes_2b_cutoff[0][1]; 
    
    for (int i=0; i<chimes_2b_cutoff.size(); i++)
        if (chimes_2b_cutoff[i][1] > max)
            max = chimes_2b_cutoff[i][1];
    
    if ((rank == 0)&&(!silent))        
        cout << "chimesFF: " << "\t" << "Setting 2-body max cutoff to: " << max << endl;
    
    return max;    
}

double chimesFF::max_cutoff_3B(bool silent)
{
    
    if (poly_orders[1] == 0)
        return 0.0;
    
    double max = max_cutoff(chimes_3b_cutoff.size(), chimes_3b_cutoff);
    
    if ((rank == 0)&&(!silent))    
        cout << "chimesFF: " << "\t" << "Setting 3-body max cutoff to: " << max << endl;
    
    return max;
    
}

double chimesFF::max_cutoff_4B(bool silent)
{
    if (poly_orders[2] == 0)
        return 0.0;
    
    double max =  max_cutoff(chimes_4b_cutoff.size(), chimes_4b_cutoff);
        
    if ((rank == 0)&&(!silent))    
        cout << "chimesFF: " << "\t" << "Setting 4-body max cutoff to: " << max << endl;
    
    return max;
}

void chimesFF::set_atomtypes(vector<string> & type_list)
{
    type_list.resize(natmtyps);
    
    for(int i=0;i<natmtyps;i++)
        type_list[i] = atmtyps[i];
}

int chimesFF::get_atom_pair_index(int pair_id)
{
    return atom_idx_pair_map[pair_id];
}

void chimesFF::build_pair_int_quad_map()
{
    // Build the pair maps for all possible quads.  Moved build_atom_and_pair_mappers out of the compute_XX routines
    // to support GPU environment without string operations.
    // This must be called prior to force evaluation.

    const int natoms = 4 ;
    const int npairs = natoms * (natoms-1) / 2 ;
    vector<int> pair_map(npairs) ;
    vector<int> typ_idxs(natoms) ;

    if ( atom_int_quad_map.size() == 0 ) return ; // No quads !
    
    pair_int_quad_map.resize(natmtyps*natmtyps*natmtyps*natmtyps) ;

    
    for ( int i = 0 ; i < natmtyps ; i++ )
    {
        typ_idxs[0] = i ;
        for ( int j = 0 ; j < natmtyps ; j++ )
        {
            typ_idxs[1] = j ;
            for ( int k = 0 ; k < natmtyps ; k++ )
            {
                typ_idxs[2] = k ;
                for ( int l = 0 ; l < natmtyps ; l++ )
                {
                    typ_idxs[3] = l ;
                    int idx = i*natmtyps*natmtyps*natmtyps + j*natmtyps*natmtyps + k*natmtyps + l ;
                    int quadidx = atom_int_quad_map[idx];

                    // Skip excluded interactions
                    if (quadidx < 0)
                        continue;

                    build_atom_and_pair_mappers(natoms, npairs, typ_idxs, quad_params_pair_typs[quadidx], pair_map);

                    // Save for re-use in force evaluators.
                    if ( quadidx >= natmtyps * natmtyps * natmtyps * natmtyps )
                    {
                        cout << "Error: quadidx out of range\n" ;
                        cout << "Quadidx = " << quadidx << endl ;
                        exit(1) ;
                    }

                    // Note: The entire vector<> is copied and stored.                  
                    pair_int_quad_map[idx] = pair_map ;
                }
            }
        }
    }
    for ( int i = 0 ; i < pair_int_quad_map.size() ; i++ )
    {
        if ( pair_int_quad_map[i].size() == 0 )
        {
		if (atom_int_quad_map[i] >= 0)
                if(rank==0){
                cout << "Error: Did not initialize pair_int_quad_map for entry " << i << endl ;}
		else
            {if(rank==0)
                cout << "Warning: Did not initialize pair_int_quad_map for excluded entry " << i << endl ;}
        }
    }   
}

void chimesFF::build_pair_int_trip_map()
// Build the pair maps for all possible triplets.  Moved build_atom_and_pair_mappers out of the compute_XX routines
// to support GPU environment without string operations.
// This must be called prior to force evaluation.
{
    const int natoms = 3 ;
    const int npairs = natoms * (natoms-1) / 2 ;
    vector<int> pair_map(npairs) ;
    vector<int> typ_idxs(natoms) ;

    if ( atom_int_trip_map.size() == 0 ) return ; // No trips !
    
    pair_int_trip_map.resize(natmtyps*natmtyps*natmtyps) ;
    
    for ( int i = 0 ; i < natmtyps ; i++ )
    {
        typ_idxs[0] = i ;
        for ( int j = 0 ; j < natmtyps ; j++ )
        {
            typ_idxs[1] = j ;
            for ( int k = 0 ; k < natmtyps ; k++ )
            {
                typ_idxs[2] = k ;
                int tripidx = atom_int_trip_map[i*natmtyps*natmtyps + j*natmtyps + k];
		
		// Skip excluded interactions
		if (tripidx < 0)
			continue;

                build_atom_and_pair_mappers(natoms, npairs, typ_idxs, trip_params_pair_typs[tripidx], pair_map);
                    
                // Save for re-use in force evaluators.
                if ( tripidx >= natmtyps * natmtyps * natmtyps * natmtyps )
                {
                    cout << "Error: tripidx out of range\n" ;
                    cout << "Tripidx = " << tripidx << endl ;
                    exit(1) ;
                }

                // Note: The entire vector<> is copied and stored.
                pair_int_trip_map[i*natmtyps*natmtyps + j*natmtyps + k] = pair_map ;
            }
        }
    }
    for ( int i = 0 ; i < pair_int_trip_map.size() ; i++ )
    {
        if ( pair_int_trip_map[i].size() == 0 )
        {
		if (atom_int_trip_map[i] >= 0)
            {if(rank==0)
            			cout << "Error: Did not initialize pair_int_trip_map for entry " << i << endl ;
            }else
            {if(rank==0)
                cout << "Warning: Did not initialize pair_int_trip_map for excluded entry " << i << endl ;}
        }
    }

}


#ifdef TABULATION
void chimesFF::read_4B_cp_direct_file(std::string factor_file, int quadidx)
{
    std::ifstream in(factor_file);

    if (!in.is_open())
    {
        std::cout << "ERROR: Could not open 4B CP-direct factor file: "
                  << factor_file << std::endl;
        exit(0);
    }

    if ((int)tab_4b_cp_direct_rank.size() <= quadidx)
    {
        tab_4b_cp_direct_rank.resize(quadidx + 1, 0);
        tab_4b_cp_direct_canon_to_param.resize(quadidx + 1);
        tab_4b_cp_direct_orders.resize(quadidx + 1);
        tab_4b_cp_direct_factor.resize(quadidx + 1);
    }

    tab_4b_cp_direct_canon_to_param[quadidx].clear();
    tab_4b_cp_direct_orders[quadidx].clear();
    tab_4b_cp_direct_factor[quadidx].clear();
    tab_4b_cp_direct_factor[quadidx].resize(6);

    std::string line;
    std::vector<std::string> items;

    int rank_read = -1;
    bool saw_header = false;

    while (std::getline(in, line))
    {
        int n = split_line(line, items);

        if (n == 0)
            continue;

        if (items[0] == "CHIMES_4B_CP_DIRECT")
        {
            saw_header = true;
        }
        else if (items[0] == "END_CHIMES_4B_CP_DIRECT")
        {
            break;
        }
        else if (items[0] == "rank")
        {
            rank_read = std::stoi(items[1]);
            tab_4b_cp_direct_rank[quadidx] = rank_read;
        }
        else if (items[0] == "canon_to_param")
        {
            tab_4b_cp_direct_canon_to_param[quadidx].clear();

            for (int i = 1; i < n; i++)
                tab_4b_cp_direct_canon_to_param[quadidx].push_back(std::stoi(items[i]));
        }
        else if (items[0] == "max_orders")
        {
            tab_4b_cp_direct_orders[quadidx].clear();

            for (int i = 1; i < n; i++)
                tab_4b_cp_direct_orders[quadidx].push_back(std::stoi(items[i]));
        }
        else if (items[0] == "factor")
        {
            if (rank_read <= 0)
            {
                std::cout << "ERROR: CP-direct factor encountered before valid rank in "
                          << factor_file << std::endl;
                exit(0);
            }

            if (n != 4)
            {
                std::cout << "ERROR: Expected factor line format: factor <slot> <nrows> <rank>"
                          << std::endl;
                std::cout << "Line: " << line << std::endl;
                exit(0);
            }

            int c = std::stoi(items[1]);
            int nrows = std::stoi(items[2]);
            int ncols = std::stoi(items[3]);

            if (c < 0 || c >= 6)
            {
                std::cout << "ERROR: CP-direct factor slot out of range: "
                          << c << std::endl;
                exit(0);
            }

            if (ncols != rank_read)
            {
                std::cout << "ERROR: CP-direct factor rank mismatch for slot "
                          << c << ". File rank = " << rank_read
                          << ", factor cols = " << ncols << std::endl;
                exit(0);
            }

            tab_4b_cp_direct_factor[quadidx][c].resize((size_t)nrows * (size_t)ncols);

            for (int p = 0; p < nrows; p++)
            {
                if (!std::getline(in, line))
                {
                    std::cout << "ERROR: Unexpected EOF reading CP-direct factor rows"
                              << std::endl;
                    exit(0);
                }

                int nr = split_line(line, items);

                if (nr != ncols + 1)
                {
                    std::cout << "ERROR: Expected " << ncols + 1
                              << " entries in CP-direct factor row, got "
                              << nr << std::endl;
                    std::cout << "Line: " << line << std::endl;
                    exit(0);
                }

                int prow = std::stoi(items[0]);

                if (prow != p)
                {
                    std::cout << "ERROR: CP-direct factor row index mismatch. Expected "
                              << p << ", got " << prow << std::endl;
                    exit(0);
                }

                for (int q = 0; q < ncols; q++)
                {
                    tab_4b_cp_direct_factor[quadidx][c][
                        (size_t)p * (size_t)ncols + (size_t)q
                    ] = static_cast<chimes_tab_real>(std::stod(items[q + 1]));
                }
            }
        }
    }

    in.close();

    if (!saw_header)
    {
        std::cout << "ERROR: Missing CHIMES_4B_CP_DIRECT header in "
                  << factor_file << std::endl;
        exit(0);
    }

    if (rank_read <= 0)
    {
        std::cout << "ERROR: Invalid or missing CP-direct rank in "
                  << factor_file << std::endl;
        exit(0);
    }

    if ((int)tab_4b_cp_direct_canon_to_param[quadidx].size() != 6)
    {
        std::cout << "ERROR: CP-direct canon_to_param must have length 6 in "
                  << factor_file << std::endl;
        exit(0);
    }

    if ((int)tab_4b_cp_direct_orders[quadidx].size() != 6)
    {
        std::cout << "ERROR: CP-direct max_orders must have length 6 in "
                  << factor_file << std::endl;
        exit(0);
    }

    for (int c = 0; c < 6; c++)
    {
        int expected_rows = tab_4b_cp_direct_orders[quadidx][c] + 1;
        int expected_size = expected_rows * rank_read;

        if ((int)tab_4b_cp_direct_factor[quadidx][c].size() != expected_size)
        {
            std::cout << "ERROR: CP-direct factor slot " << c
                      << " has wrong size. Expected " << expected_size
                      << ", got "
                      << tab_4b_cp_direct_factor[quadidx][c].size()
                      << std::endl;
            exit(0);
        }
    }

    if (rank == 0)
    {
        std::cout << "chimesFF: Read 4B CP-direct factor file for quad type "
                  << quadidx << std::endl;
        std::cout << "chimesFF: \tfile = " << factor_file << std::endl;
        std::cout << "chimesFF: \trank = " << rank_read << std::endl;
        std::cout << "chimesFF: \tcanon_to_param:";

        for (int c = 0; c < 6; c++)
            std::cout << " " << tab_4b_cp_direct_canon_to_param[quadidx][c];

        std::cout << std::endl;
    }
}
#endif
#ifdef TABULATION
void chimesFF::read_4B_svd4x2_meta(string meta_file, int quadidx)
{
    ifstream in(meta_file);
    if (!in.is_open())
    {
        cout << "ERROR: Could not open 4B SVD4X2 metadata file: "
             << meta_file << endl;
        exit(0);
    }

    if ((int)tab_4b_svd4x2_rank.size() <= quadidx)
    {
        tab_4b_svd4x2_rank.resize(quadidx+1, 0);
        tab_4b_svd4x2_canon_to_param.resize(quadidx+1);
        tab_4b_svd4x2_canonical_pair_types.resize(quadidx+1);
        tab_4b_svd4x2_left.resize(quadidx+1);
        tab_4b_svd4x2_right.resize(quadidx+1);
    }

    string line;
    vector<string> items;

    int rank_read = -1;
    vector<int> canon_to_param;
    vector<string> canonical_pair_types;

    while (getline(in, line))
    {
        int n = split_line(line, items);
        if (n == 0) continue;

        if (items[0] == "rank")
        {
            rank_read = stoi(items[1]);
        }
        else if (items[0] == "canon_to_param")
        {
            canon_to_param.clear();
            for (int i=1; i<n; i++)
                canon_to_param.push_back(stoi(items[i]));
        }
        else if (items[0] == "pair_types_canonical" || items[0] == "canonical_pair_types")
        {
            canonical_pair_types.clear();
            for (int i=1; i<n; i++)
                canonical_pair_types.push_back(items[i]);
        }
    }

    in.close();

    if (rank_read <= 0)
    {
        cout << "ERROR: Invalid or missing rank in " << meta_file << endl;
        exit(0);
    }

    if ((int)canon_to_param.size() != 6)
    {
        cout << "ERROR: Missing or invalid canon_to_param in "
             << meta_file << endl;
        exit(0);
    }

    tab_4b_svd4x2_rank[quadidx] = rank_read;
    tab_4b_svd4x2_canon_to_param[quadidx] = canon_to_param;
    tab_4b_svd4x2_canonical_pair_types[quadidx] = canonical_pair_types;

    if (rank == 0)
    {
        cout << "chimesFF: Read 4B SVD4X2 metadata for quad type "
             << quadidx << endl;
        cout << "chimesFF: \trank = " << rank_read << endl;
    }
}
#endif

#ifdef TABULATION
void chimesFF::read_4B_svd3x3_meta(string meta_file, int quadidx)
{
    ifstream in(meta_file);
    if (!in.is_open())
    {
        cout << "ERROR: Could not open 4B SVD3X3 metadata file: "
             << meta_file << endl;
        exit(0);
    }

    if ((int)tab_4b_svd3x3_rank.size() <= quadidx)
    {
        tab_4b_svd3x3_rank.resize(quadidx+1, 0);
        tab_4b_svd3x3_canon_to_param.resize(quadidx+1);
        tab_4b_svd3x3_canonical_pair_types.resize(quadidx+1);
        tab_4b_svd3x3_left.resize(quadidx+1);
        tab_4b_svd3x3_right.resize(quadidx+1);
    }

    string line;
    vector<string> items;

    int rank_read = -1;
    vector<int> canon_to_param;
    vector<string> canonical_pair_types;

    while (getline(in, line))
    {
        int n = split_line(line, items);
        if (n == 0) continue;

        if (items[0] == "rank")
        {
            rank_read = stoi(items[1]);
        }
        else if (items[0] == "canon_to_param")
        {
            canon_to_param.clear();
            for (int i=1; i<n; i++)
                canon_to_param.push_back(stoi(items[i]));
        }
        else if (items[0] == "pair_types_canonical" || items[0] == "canonical_pair_types")
        {
            canonical_pair_types.clear();
            for (int i=1; i<n; i++)
                canonical_pair_types.push_back(items[i]);
        }
    }

    in.close();

    if (rank_read <= 0)
    {
        cout << "ERROR: Invalid or missing rank in " << meta_file << endl;
        exit(0);
    }

    if ((int)canon_to_param.size() != 6)
    {
        cout << "ERROR: Missing or invalid canon_to_param in "
             << meta_file << endl;
        exit(0);
    }

    tab_4b_svd3x3_rank[quadidx] = rank_read;
    tab_4b_svd3x3_canon_to_param[quadidx] = canon_to_param;
    tab_4b_svd3x3_canonical_pair_types[quadidx] = canonical_pair_types;

    if (rank == 0)
    {
        cout << "chimesFF: Read 4B SVD3X3 metadata for quad type "
             << quadidx << endl;
        cout << "chimesFF: \trank = " << rank_read << endl;
        cout << "chimesFF: \tcanon_to_param:";
        for (int i=0; i<6; i++)
            cout << " " << canon_to_param[i];
        cout << endl;
    }
}
#endif

#ifdef TABULATION
void chimesFF::read_4B_svd4x2_tab(string data_file, int quadidx, bool left_side)
{
    ifstream in(data_file);
    if (!in.is_open())
    {
        cout << "ERROR: Could not open 4B SVD4X2 table file: "
             << data_file << endl;
        exit(0);
    }

    if ((int)tab_4b_svd4x2_rank.size() <= quadidx || tab_4b_svd4x2_rank[quadidx] <= 0)
    {
        cout << "ERROR: Must read SVD4X2 metadata before data file for quad type "
             << quadidx << endl;
        exit(0);
    }

    const int R = tab_4b_svd4x2_rank[quadidx];
    const int ndim = left_side ? 4 : 2;
    const int nblocks = ndim + 1;

    string line;
    vector<string> items;

    line = get_next_line(in);
    int nrows = stoi(line);

    int ngrid;
    if (ndim == 4)
        ngrid = (int)round(sqrt(sqrt((double)nrows)));
    else
        ngrid = (int)round(sqrt((double)nrows));

    int check = 1;
    for (int d=0; d<ndim; d++)
        check *= ngrid;

    if (check != nrows)
    {
        cout << "ERROR: SVD4X2 table row count incompatible with ndim="
             << ndim << ": " << nrows << endl;
        exit(0);
    }

    SVD4x2SideTable &tab =
        left_side ? tab_4b_svd4x2_left[quadidx]
                  : tab_4b_svd4x2_right[quadidx];

    tab.ndim = ndim;
    tab.rank = R;
    tab.ngrid = ngrid;

    if (ndim == 4)
    {
        tab.stride[0] = ngrid*ngrid*ngrid;
        tab.stride[1] = ngrid*ngrid;
        tab.stride[2] = ngrid;
        tab.stride[3] = 1;
    }
    else
    {
        tab.stride[0] = ngrid;
        tab.stride[1] = 1;
        tab.stride[2] = 0;
        tab.stride[3] = 0;
    }

    tab.block.resize(nblocks);
    for (int b=0; b<nblocks; b++)
        tab.block[b].resize((size_t)nrows * (size_t)R);

    for (int row=0; row<nrows; row++)
    {
        line = get_next_line(in);
        int n = split_line(line, items);

        int expected = ndim + nblocks*R;
        if (n != expected)
        {
            cout << "ERROR: Expected " << expected
                 << " entries in SVD4X2 row, got " << n << endl;
            cout << "Line: " << line << endl;
            exit(0);
        }

        double x[4] = {0.0,0.0,0.0,0.0};
        for (int d=0; d<ndim; d++)
            x[d] = stod(items[d]);

        if (row == 0)
        {
            for (int d=0; d<ndim; d++)
                tab.r0[d] = x[d];
        }

        for (int d=0; d<ndim; d++)
        {
            if (row == tab.stride[d])
                tab.dr[d] = x[d] - tab.r0[d];
        }

        size_t off = (size_t)row * (size_t)R;

        int offset = ndim;
        for (int b=0; b<nblocks; b++)
        {
            for (int p=0; p<R; p++)
                tab.block[b][off+p] = static_cast<float>(stod(items[offset + b*R + p]));
        }
    }

    in.close();

    for (int d=0; d<ndim; d++)
    {
        if (tab.dr[d] <= 0.0)
        {
            cout << "ERROR: Invalid SVD4X2 grid spacing in "
                 << data_file << " dim " << d << endl;
            exit(0);
        }

        tab.invdr[d] = 1.0 / tab.dr[d];
    }

    if (rank == 0)
    {
        cout << "chimesFF: Read 4B SVD4X2 "
             << (left_side ? "left 4D" : "right 2D")
             << " table for quad type " << quadidx << endl;
        cout << "chimesFF: \tfile  = " << data_file << endl;
        cout << "chimesFF: \tndim  = " << ndim << endl;
        cout << "chimesFF: \tngrid = " << ngrid << endl;
        cout << "chimesFF: \trank  = " << R << endl;
        cout << "chimesFF: \tnrows = " << nrows << endl;
    }
}
#endif

#ifdef TABULATION
void chimesFF::interpolateSVD4x2SideLinear(const SVD4x2SideTable &tab, const double *rquery, double **out_blocks)
{
    const int ndim = tab.ndim;
    const int R = tab.rank;
    const int ngrid = tab.ngrid;
    const int nblocks = ndim + 1;

    int i[4] = {0,0,0,0};
    double t[4] = {0.0,0.0,0.0,0.0};

    for (int d=0; d<ndim; d++)
    {
        i[d] = (int)((rquery[d] - tab.r0[d]) * tab.invdr[d]);

        if (i[d] < 0) i[d] = 0;
        if (i[d] > ngrid-2) i[d] = ngrid-2;

        t[d] = (rquery[d] - (tab.r0[d] + i[d]*tab.dr[d])) * tab.invdr[d];

        if (t[d] < 0.0) t[d] = 0.0;
        if (t[d] > 1.0) t[d] = 1.0;
    }

    for (int b=0; b<nblocks; b++)
    {
        double *out = out_blocks[b];

        for (int p=0; p<R; p++)
            out[p] = 0.0;
    }

    const int ncorners = 1 << ndim;

    for (int corner=0; corner<ncorners; corner++)
    {
        double w = 1.0;
        int idx = 0;

        for (int d=0; d<ndim; d++)
        {
            int bit = (corner >> d) & 1;
            int id = i[d] + bit;
            w *= bit ? t[d] : (1.0 - t[d]);
            idx += id * tab.stride[d];
        }

        size_t off = (size_t)idx * (size_t)R;

        for (int b=0; b<nblocks; b++)
        {
            const float *src = tab.block[b].data() + off;
            double *out = out_blocks[b];

            for (int p=0; p<R; p++)
                out[p] += w * (double)src[p];
        }
    }
}
#endif

#ifdef TABULATION
void chimesFF::read_4B_svd3x3_tab(string data_file, int quadidx, bool left_side)
{
    ifstream in(data_file);
    if (!in.is_open())
    {
        cout << "ERROR: Could not open 4B SVD3X3 table file: "
             << data_file << endl;
        exit(0);
    }

    if ((int)tab_4b_svd3x3_rank.size() <= quadidx || tab_4b_svd3x3_rank[quadidx] <= 0)
    {
        cout << "ERROR: Must read SVD3X3 metadata before data file for quad type "
             << quadidx << endl;
        exit(0);
    }

    int R = tab_4b_svd3x3_rank[quadidx];

    string line;
    vector<string> items;

    line = get_next_line(in);
    int nrows = stoi(line);

    int ngrid = (int)round(cbrt((double)nrows));
    if (ngrid * ngrid * ngrid != nrows)
    {
        cout << "ERROR: SVD3X3 table row count is not a perfect cube: "
             << nrows << endl;
        exit(0);
    }

    SVD3x3SideTable &tab =
        left_side ? tab_4b_svd3x3_left[quadidx]
                  : tab_4b_svd3x3_right[quadidx];

    tab.rank = R;
    tab.ngrid = ngrid;
    tab.stride0 = ngrid * ngrid;
    tab.stride1 = ngrid;
    tab.stride2 = 1;

    size_t total = (size_t)nrows * R;

    tab.val.resize(total);
    tab.d0.resize(total);
    tab.d1.resize(total);
    tab.d2.resize(total);

    for (int row=0; row<nrows; row++)
    {
        line = get_next_line(in);
        int n = split_line(line, items);

        int expected = 3 + 4*R;
        if (n != expected)
        {
            cout << "ERROR: Expected " << expected
                 << " entries in SVD3X3 row, got " << n << endl;
            cout << "Line: " << line << endl;
            exit(0);
        }

        double x0 = stod(items[0]);
        double x1 = stod(items[1]);
        double x2 = stod(items[2]);

        if (row == 0)
        {
            tab.r0[0] = x0;
            tab.r0[1] = x1;
            tab.r0[2] = x2;
        }

        if (row == tab.stride0)
            tab.dr[0] = x0 - tab.r0[0];

        if (row == tab.stride1)
            tab.dr[1] = x1 - tab.r0[1];

        if (row == 1)
            tab.dr[2] = x2 - tab.r0[2];

        size_t off = (size_t)row * R;

        int start_val = 3;
        int start_d0  = start_val + R;
        int start_d1  = start_d0  + R;
        int start_d2  = start_d1  + R;

        for (int p=0; p<R; p++)
        {
            tab.val[off+p] = stod(items[start_val+p]);
            tab.d0 [off+p] = stod(items[start_d0 +p]);
            tab.d1 [off+p] = stod(items[start_d1 +p]);
            tab.d2 [off+p] = stod(items[start_d2 +p]);
        }
    }

    in.close();

    for (int d=0; d<3; d++)
    {
        if (tab.dr[d] <= 0.0)
        {
            cout << "ERROR: Invalid grid spacing in SVD3X3 table "
                 << data_file << " dim " << d << endl;
            exit(0);
        }

        tab.invdr[d] = 1.0 / tab.dr[d];
    }

    if (rank == 0)
    {
        cout << "chimesFF: Read 4B SVD3X3 "
             << (left_side ? "left" : "right")
             << " table for quad type " << quadidx << endl;
        cout << "chimesFF: \tfile  = " << data_file << endl;
        cout << "chimesFF: \tngrid = " << ngrid << endl;
        cout << "chimesFF: \trank  = " << R << endl;
        cout << "chimesFF: \tnrows = " << nrows << endl;
    }
}
#endif
#ifdef TABULATION
void chimesFF::interpolateSVD3x3SideLinear(const SVD3x3SideTable &tab, const double *rquery, double *val, double *d0, double *d1, double *d2)
{
    const int R = tab.rank;
    const int ngrid = tab.ngrid;

    int i0 = (int)((rquery[0] - tab.r0[0]) * tab.invdr[0]);
    int i1 = (int)((rquery[1] - tab.r0[1]) * tab.invdr[1]);
    int i2 = (int)((rquery[2] - tab.r0[2]) * tab.invdr[2]);

    if (i0 < 0) i0 = 0;
    if (i1 < 0) i1 = 0;
    if (i2 < 0) i2 = 0;

    if (i0 > ngrid-2) i0 = ngrid-2;
    if (i1 > ngrid-2) i1 = ngrid-2;
    if (i2 > ngrid-2) i2 = ngrid-2;

    double t0 = (rquery[0] - (tab.r0[0] + i0*tab.dr[0])) * tab.invdr[0];
    double t1 = (rquery[1] - (tab.r0[1] + i1*tab.dr[1])) * tab.invdr[1];
    double t2 = (rquery[2] - (tab.r0[2] + i2*tab.dr[2])) * tab.invdr[2];

    if (t0 < 0.0) t0 = 0.0;
    if (t1 < 0.0) t1 = 0.0;
    if (t2 < 0.0) t2 = 0.0;

    if (t0 > 1.0) t0 = 1.0;
    if (t1 > 1.0) t1 = 1.0;
    if (t2 > 1.0) t2 = 1.0;

    const double a0 = 1.0 - t0;
    const double a1 = 1.0 - t1;
    const double a2 = 1.0 - t2;

    const double b0 = t0;
    const double b1 = t1;
    const double b2 = t2;

    const int idx000 = i0*tab.stride0 + i1*tab.stride1 + i2;
    const int idx001 = idx000 + 1;
    const int idx010 = idx000 + tab.stride1;
    const int idx011 = idx010 + 1;
    const int idx100 = idx000 + tab.stride0;
    const int idx101 = idx100 + 1;
    const int idx110 = idx100 + tab.stride1;
    const int idx111 = idx110 + 1;

    const double w000 = a0*a1*a2;
    const double w001 = a0*a1*b2;
    const double w010 = a0*b1*a2;
    const double w011 = a0*b1*b2;
    const double w100 = b0*a1*a2;
    const double w101 = b0*a1*b2;
    const double w110 = b0*b1*a2;
    const double w111 = b0*b1*b2;

    const size_t o000 = (size_t)idx000 * (size_t)R;
    const size_t o001 = (size_t)idx001 * (size_t)R;
    const size_t o010 = (size_t)idx010 * (size_t)R;
    const size_t o011 = (size_t)idx011 * (size_t)R;
    const size_t o100 = (size_t)idx100 * (size_t)R;
    const size_t o101 = (size_t)idx101 * (size_t)R;
    const size_t o110 = (size_t)idx110 * (size_t)R;
    const size_t o111 = (size_t)idx111 * (size_t)R;

    const float *V  = tab.val.data();
    const float *D0 = tab.d0.data();
    const float *D1 = tab.d1.data();
    const float *D2 = tab.d2.data();

    for (int p=0; p<R; p++)
    {
        val[p] =
            w000*(double)V[o000+p] + w001*(double)V[o001+p] +
            w010*(double)V[o010+p] + w011*(double)V[o011+p] +
            w100*(double)V[o100+p] + w101*(double)V[o101+p] +
            w110*(double)V[o110+p] + w111*(double)V[o111+p];

        d0[p] =
            w000*(double)D0[o000+p] + w001*(double)D0[o001+p] +
            w010*(double)D0[o010+p] + w011*(double)D0[o011+p] +
            w100*(double)D0[o100+p] + w101*(double)D0[o101+p] +
            w110*(double)D0[o110+p] + w111*(double)D0[o111+p];

        d1[p] =
            w000*(double)D1[o000+p] + w001*(double)D1[o001+p] +
            w010*(double)D1[o010+p] + w011*(double)D1[o011+p] +
            w100*(double)D1[o100+p] + w101*(double)D1[o101+p] +
            w110*(double)D1[o110+p] + w111*(double)D1[o111+p];

        d2[p] =
            w000*(double)D2[o000+p] + w001*(double)D2[o001+p] +
            w010*(double)D2[o010+p] + w011*(double)D2[o011+p] +
            w100*(double)D2[o100+p] + w101*(double)D2[o101+p] +
            w110*(double)D2[o110+p] + w111*(double)D2[o111+p];
    }
}
#endif

#ifdef TABULATION
void chimesFF::compute_4B_svd4x2_tab(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes4BTmp & tmp)
{
    vector<double> dummy_force_scalar(6);
    compute_4B_svd4x2_tab(dx, dr, typ_idxs, force, stress, energy, tmp, dummy_force_scalar);
}
#endif

#ifdef TABULATION
void chimesFF::compute_4B_svd4x2_tab(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes4BTmp & tmp, vector<double> & force_scalar_in)
{
    const int npairs = 6;

    int idx = typ_idxs[0]*natmtyps*natmtyps*natmtyps
            + typ_idxs[1]*natmtyps*natmtyps
            + typ_idxs[2]*natmtyps
            + typ_idxs[3];

    int quadidx = atom_int_quad_map[idx];
    if (quadidx < 0)
        return;

    if ((int)tab_4b_svd4x2_rank.size() <= quadidx || tab_4b_svd4x2_rank[quadidx] <= 0)
    {
#ifdef FINGERPRINT
        vector<vector<double>> dummy_clusters_4b;
        compute_4B(dx, dr, typ_idxs, force, stress, energy, tmp, force_scalar_in, dummy_clusters_4b, false);
#else
        compute_4B(dx, dr, typ_idxs, force, stress, energy, tmp, force_scalar_in);
#endif
        return;
    }

    vector<int> &mapped_pair_idx = pair_int_quad_map[idx];

    for (int p=0; p<npairs; p++)
    {
        if (dx[p] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[p]])
            return;
    }

    int param_to_runtime[6];

    for (int r=0; r<6; r++)
        param_to_runtime[mapped_pair_idx[r]] = r;

    int canon_to_runtime[6];

    for (int c=0; c<6; c++)
    {
        int pslot;

        if ((int)tab_4b_svd4x2_canon_to_param[quadidx].size() == 6)
            pslot = tab_4b_svd4x2_canon_to_param[quadidx][c];
        else
            pslot = c;

        canon_to_runtime[c] = param_to_runtime[pslot];
    }

    double rleft[4];
    double rright[2];

    rleft[0] = dx[canon_to_runtime[0]];
    rleft[1] = dx[canon_to_runtime[1]];
    rleft[2] = dx[canon_to_runtime[2]];
    rleft[3] = dx[canon_to_runtime[3]];

    rright[0] = dx[canon_to_runtime[4]];
    rright[1] = dx[canon_to_runtime[5]];

    const SVD4x2SideTable &left_tab  = tab_4b_svd4x2_left[quadidx];
    const SVD4x2SideTable &right_tab = tab_4b_svd4x2_right[quadidx];

    int R = tab_4b_svd4x2_rank[quadidx];

    tmp.resize_svd4_rank(R);

    double *L  = tmp.svd4_L.data();
    double *L0 = tmp.svd4_L0.data();
    double *L1 = tmp.svd4_L1.data();
    double *L2 = tmp.svd4_L2.data();
    double *L3 = tmp.svd4_L3.data();

    double *RR = tmp.svd4_R.data();
    double *R0 = tmp.svd4_R0.data();
    double *R1 = tmp.svd4_R1.data();

    double *left_blocks[5] = {L, L0, L1, L2, L3};
    double *right_blocks[3] = {RR, R0, R1};

    interpolateSVD4x2SideLinear(left_tab, rleft, left_blocks);
    interpolateSVD4x2SideLinear(right_tab, rright, right_blocks);

    double e4 = 0.0;

    double dL0 = 0.0;
    double dL1 = 0.0;
    double dL2 = 0.0;
    double dL3 = 0.0;

    double dR0 = 0.0;
    double dR1 = 0.0;

    for (int p=0; p<R; p++)
    {
        const double lp = L[p];
        const double rp = RR[p];

        e4  += lp * rp;

        dL0 += L0[p] * rp;
        dL1 += L1[p] * rp;
        dL2 += L2[p] * rp;
        dL3 += L3[p] * rp;

        dR0 += lp * R0[p];
        dR1 += lp * R1[p];
    }

    energy += e4;

    double dE_pair[6] = {0.0,0.0,0.0,0.0,0.0,0.0};

    dE_pair[canon_to_runtime[0]] = dL0;
    dE_pair[canon_to_runtime[1]] = dL1;
    dE_pair[canon_to_runtime[2]] = dL2;
    dE_pair[canon_to_runtime[3]] = dL3;
    dE_pair[canon_to_runtime[4]] = dR0;
    dE_pair[canon_to_runtime[5]] = dR1;

    double force_scalar[6];

    for (int p=0; p<6; p++)
        force_scalar[p] = dE_pair[p] / dx[p];

#ifdef USE_DISTANCE_TENSOR
    double dr2[CHDIM*CHDIM*npairs*npairs];
    init_distance_tensor(dr2, dr, npairs);
#endif

    // ij
    force[0*CHDIM+0] += force_scalar[0] * dr[0*CHDIM+0];
    force[0*CHDIM+1] += force_scalar[0] * dr[0*CHDIM+1];
    force[0*CHDIM+2] += force_scalar[0] * dr[0*CHDIM+2];
    force[1*CHDIM+0] -= force_scalar[0] * dr[0*CHDIM+0];
    force[1*CHDIM+1] -= force_scalar[0] * dr[0*CHDIM+1];
    force[1*CHDIM+2] -= force_scalar[0] * dr[0*CHDIM+2];

    // ik
    force[0*CHDIM+0] += force_scalar[1] * dr[1*CHDIM+0];
    force[0*CHDIM+1] += force_scalar[1] * dr[1*CHDIM+1];
    force[0*CHDIM+2] += force_scalar[1] * dr[1*CHDIM+2];
    force[2*CHDIM+0] -= force_scalar[1] * dr[1*CHDIM+0];
    force[2*CHDIM+1] -= force_scalar[1] * dr[1*CHDIM+1];
    force[2*CHDIM+2] -= force_scalar[1] * dr[1*CHDIM+2];

    // il
    force[0*CHDIM+0] += force_scalar[2] * dr[2*CHDIM+0];
    force[0*CHDIM+1] += force_scalar[2] * dr[2*CHDIM+1];
    force[0*CHDIM+2] += force_scalar[2] * dr[2*CHDIM+2];
    force[3*CHDIM+0] -= force_scalar[2] * dr[2*CHDIM+0];
    force[3*CHDIM+1] -= force_scalar[2] * dr[2*CHDIM+1];
    force[3*CHDIM+2] -= force_scalar[2] * dr[2*CHDIM+2];

    // jk
    force[1*CHDIM+0] += force_scalar[3] * dr[3*CHDIM+0];
    force[1*CHDIM+1] += force_scalar[3] * dr[3*CHDIM+1];
    force[1*CHDIM+2] += force_scalar[3] * dr[3*CHDIM+2];
    force[2*CHDIM+0] -= force_scalar[3] * dr[3*CHDIM+0];
    force[2*CHDIM+1] -= force_scalar[3] * dr[3*CHDIM+1];
    force[2*CHDIM+2] -= force_scalar[3] * dr[3*CHDIM+2];

    // jl
    force[1*CHDIM+0] += force_scalar[4] * dr[4*CHDIM+0];
    force[1*CHDIM+1] += force_scalar[4] * dr[4*CHDIM+1];
    force[1*CHDIM+2] += force_scalar[4] * dr[4*CHDIM+2];
    force[3*CHDIM+0] -= force_scalar[4] * dr[4*CHDIM+0];
    force[3*CHDIM+1] -= force_scalar[4] * dr[4*CHDIM+1];
    force[3*CHDIM+2] -= force_scalar[4] * dr[4*CHDIM+2];

    // kl
    force[2*CHDIM+0] += force_scalar[5] * dr[5*CHDIM+0];
    force[2*CHDIM+1] += force_scalar[5] * dr[5*CHDIM+1];
    force[2*CHDIM+2] += force_scalar[5] * dr[5*CHDIM+2];
    force[3*CHDIM+0] -= force_scalar[5] * dr[5*CHDIM+0];
    force[3*CHDIM+1] -= force_scalar[5] * dr[5*CHDIM+1];
    force[3*CHDIM+2] -= force_scalar[5] * dr[5*CHDIM+2];

#ifdef USE_DISTANCE_TENSOR
    for (int p=0; p<6; p++)
    {
        stress[0] -= force_scalar[p] * dr2_4B(dr2,p,0,p,0);
        stress[1] -= force_scalar[p] * dr2_4B(dr2,p,0,p,1);
        stress[2] -= force_scalar[p] * dr2_4B(dr2,p,0,p,2);
        stress[3] -= force_scalar[p] * dr2_4B(dr2,p,1,p,1);
        stress[4] -= force_scalar[p] * dr2_4B(dr2,p,1,p,2);
        stress[5] -= force_scalar[p] * dr2_4B(dr2,p,2,p,2);
    }
#else
    for (int p=0; p<6; p++)
    {
        stress[0] -= force_scalar[p] * dr[p*CHDIM+0] * dr[p*CHDIM+0];
        stress[1] -= force_scalar[p] * dr[p*CHDIM+0] * dr[p*CHDIM+1];
        stress[2] -= force_scalar[p] * dr[p*CHDIM+0] * dr[p*CHDIM+2];
        stress[3] -= force_scalar[p] * dr[p*CHDIM+1] * dr[p*CHDIM+1];
        stress[4] -= force_scalar[p] * dr[p*CHDIM+1] * dr[p*CHDIM+2];
        stress[5] -= force_scalar[p] * dr[p*CHDIM+2] * dr[p*CHDIM+2];
    }
#endif

    for (int p=0; p<6; p++)
        force_scalar_in[p] = force_scalar[p];
}
#endif

#ifdef TABULATION
void chimesFF::compute_4B_svd3x3_tab(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes4BTmp & tmp)
{
    vector<double> dummy_force_scalar(6);
    compute_4B_svd3x3_tab(dx, dr, typ_idxs, force, stress, energy, tmp, dummy_force_scalar);
}
#endif

#ifdef TABULATION
void chimesFF::compute_4B_svd3x3_tab(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes4BTmp & tmp, vector<double> & force_scalar_in)
{
    const int npairs = 6;

    const int idx = typ_idxs[0]*natmtyps*natmtyps*natmtyps
                  + typ_idxs[1]*natmtyps*natmtyps
                  + typ_idxs[2]*natmtyps
                  + typ_idxs[3];

    const int quadidx = atom_int_quad_map[idx];

    if (quadidx < 0)
        return;

    if ((int)tab_4b_svd3x3_rank.size() <= quadidx || tab_4b_svd3x3_rank[quadidx] <= 0)
    {
#ifdef FINGERPRINT
        vector<vector<double>> dummy_clusters_4b;
        compute_4B(dx, dr, typ_idxs, force, stress, energy, tmp, force_scalar_in, dummy_clusters_4b, false);
#else
        compute_4B(dx, dr, typ_idxs, force, stress, energy, tmp, force_scalar_in);
#endif
        return;
    }

    vector<int> &mapped_pair_idx = pair_int_quad_map[idx];

    // Cutoff check.
    for (int p=0; p<npairs; p++)
    {
        if (dx[p] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[p]])
            return;
    }

    // Build canonical-to-runtime map.
    int param_to_runtime[6];

    for (int r=0; r<6; r++)
        param_to_runtime[mapped_pair_idx[r]] = r;

    int canon_to_runtime[6];

    for (int c=0; c<6; c++)
    {
        int pslot;

        if ((int)tab_4b_svd3x3_canon_to_param[quadidx].size() == 6)
            pslot = tab_4b_svd3x3_canon_to_param[quadidx][c];
        else
            pslot = c;

        canon_to_runtime[c] = param_to_runtime[pslot];
    }

    // Canonical slots on each side of the 3|3 cut, as written in the metadata
    // by SVD-SGR-3x3.py (default left = 0,1,3 ; right = 2,4,5).
    // (Previously this path assumed 0,1,2 | 3,4,5, which does not match the
    // generator and gave wrong energies/forces whenever triplet reuse was off.)
    int left_dims[3]  = {0, 1, 3};
    int right_dims[3] = {2, 4, 5};

    if ((int)tab_4b_svd3x3_left_dims.size() > quadidx && (int)tab_4b_svd3x3_left_dims[quadidx].size() == 3)
        for (int q = 0; q < 3; q++)
            left_dims[q] = tab_4b_svd3x3_left_dims[quadidx][q];

    if ((int)tab_4b_svd3x3_right_dims.size() > quadidx && (int)tab_4b_svd3x3_right_dims[quadidx].size() == 3)
        for (int q = 0; q < 3; q++)
            right_dims[q] = tab_4b_svd3x3_right_dims[quadidx][q];

    double rleft[3];
    double rright[3];

    for (int q = 0; q < 3; q++)
    {
        rleft[q]  = dx[canon_to_runtime[left_dims[q]]];
        rright[q] = dx[canon_to_runtime[right_dims[q]]];
    }

    const SVD3x3SideTable &left_tab  = tab_4b_svd3x3_left[quadidx];
    const SVD3x3SideTable &right_tab = tab_4b_svd3x3_right[quadidx];

    const int R = tab_4b_svd3x3_rank[quadidx];

    if (left_tab.rank != R || right_tab.rank != R)
    {
        cout << "ERROR: SVD3X3 rank mismatch for quad type "
             << quadidx << endl;
        exit(0);
    }

    // Reuse scratch memory instead of allocating vectors every call.
    tmp.resize_svd_rank(R);

    double *X  = tmp.svd_X.data();
    double *X0 = tmp.svd_X0.data();
    double *X1 = tmp.svd_X1.data();
    double *X2 = tmp.svd_X2.data();

    double *Y  = tmp.svd_Y.data();
    double *Y0 = tmp.svd_Y0.data();
    double *Y1 = tmp.svd_Y1.data();
    double *Y2 = tmp.svd_Y2.data();

    interpolateSVD3x3SideLinear(left_tab, rleft, X, X0, X1, X2);

    interpolateSVD3x3SideLinear(right_tab, rright, Y, Y0, Y1, Y2);

    double e4  = 0.0;

    double dL0 = 0.0;
    double dL1 = 0.0;
    double dL2 = 0.0;

    double dR0 = 0.0;
    double dR1 = 0.0;
    double dR2 = 0.0;

    for (int p=0; p<R; p++)
    {
        const double xp  = X[p];
        const double yp  = Y[p];

        e4  += xp    * yp;

        dL0 += X0[p] * yp;
        dL1 += X1[p] * yp;
        dL2 += X2[p] * yp;

        dR0 += xp    * Y0[p];
        dR1 += xp    * Y1[p];
        dR2 += xp    * Y2[p];
    }

    energy += e4;

    double dE_pair[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

    dE_pair[canon_to_runtime[left_dims[0]]]  = dL0;
    dE_pair[canon_to_runtime[left_dims[1]]]  = dL1;
    dE_pair[canon_to_runtime[left_dims[2]]]  = dL2;

    dE_pair[canon_to_runtime[right_dims[0]]] = dR0;
    dE_pair[canon_to_runtime[right_dims[1]]] = dR1;
    dE_pair[canon_to_runtime[right_dims[2]]] = dR2;

    double force_scalar[6];

    for (int p=0; p<6; p++)
        force_scalar[p] = dE_pair[p] / dx[p];

#ifdef USE_DISTANCE_TENSOR
    double dr2[CHDIM*CHDIM*npairs*npairs];
    init_distance_tensor(dr2, dr, npairs);
#endif

    // ij
    force[0*CHDIM+0] += force_scalar[0] * dr[0*CHDIM+0];
    force[0*CHDIM+1] += force_scalar[0] * dr[0*CHDIM+1];
    force[0*CHDIM+2] += force_scalar[0] * dr[0*CHDIM+2];
    force[1*CHDIM+0] -= force_scalar[0] * dr[0*CHDIM+0];
    force[1*CHDIM+1] -= force_scalar[0] * dr[0*CHDIM+1];
    force[1*CHDIM+2] -= force_scalar[0] * dr[0*CHDIM+2];

    // ik
    force[0*CHDIM+0] += force_scalar[1] * dr[1*CHDIM+0];
    force[0*CHDIM+1] += force_scalar[1] * dr[1*CHDIM+1];
    force[0*CHDIM+2] += force_scalar[1] * dr[1*CHDIM+2];
    force[2*CHDIM+0] -= force_scalar[1] * dr[1*CHDIM+0];
    force[2*CHDIM+1] -= force_scalar[1] * dr[1*CHDIM+1];
    force[2*CHDIM+2] -= force_scalar[1] * dr[1*CHDIM+2];

    // il
    force[0*CHDIM+0] += force_scalar[2] * dr[2*CHDIM+0];
    force[0*CHDIM+1] += force_scalar[2] * dr[2*CHDIM+1];
    force[0*CHDIM+2] += force_scalar[2] * dr[2*CHDIM+2];
    force[3*CHDIM+0] -= force_scalar[2] * dr[2*CHDIM+0];
    force[3*CHDIM+1] -= force_scalar[2] * dr[2*CHDIM+1];
    force[3*CHDIM+2] -= force_scalar[2] * dr[2*CHDIM+2];

    // jk
    force[1*CHDIM+0] += force_scalar[3] * dr[3*CHDIM+0];
    force[1*CHDIM+1] += force_scalar[3] * dr[3*CHDIM+1];
    force[1*CHDIM+2] += force_scalar[3] * dr[3*CHDIM+2];
    force[2*CHDIM+0] -= force_scalar[3] * dr[3*CHDIM+0];
    force[2*CHDIM+1] -= force_scalar[3] * dr[3*CHDIM+1];
    force[2*CHDIM+2] -= force_scalar[3] * dr[3*CHDIM+2];

    // jl
    force[1*CHDIM+0] += force_scalar[4] * dr[4*CHDIM+0];
    force[1*CHDIM+1] += force_scalar[4] * dr[4*CHDIM+1];
    force[1*CHDIM+2] += force_scalar[4] * dr[4*CHDIM+2];
    force[3*CHDIM+0] -= force_scalar[4] * dr[4*CHDIM+0];
    force[3*CHDIM+1] -= force_scalar[4] * dr[4*CHDIM+1];
    force[3*CHDIM+2] -= force_scalar[4] * dr[4*CHDIM+2];

    // kl
    force[2*CHDIM+0] += force_scalar[5] * dr[5*CHDIM+0];
    force[2*CHDIM+1] += force_scalar[5] * dr[5*CHDIM+1];
    force[2*CHDIM+2] += force_scalar[5] * dr[5*CHDIM+2];
    force[3*CHDIM+0] -= force_scalar[5] * dr[5*CHDIM+0];
    force[3*CHDIM+1] -= force_scalar[5] * dr[5*CHDIM+1];
    force[3*CHDIM+2] -= force_scalar[5] * dr[5*CHDIM+2];

#ifdef USE_DISTANCE_TENSOR
    for (int p=0; p<6; p++)
    {
        stress[0] -= force_scalar[p] * dr2_4B(dr2,p,0,p,0);
        stress[1] -= force_scalar[p] * dr2_4B(dr2,p,0,p,1);
        stress[2] -= force_scalar[p] * dr2_4B(dr2,p,0,p,2);
        stress[3] -= force_scalar[p] * dr2_4B(dr2,p,1,p,1);
        stress[4] -= force_scalar[p] * dr2_4B(dr2,p,1,p,2);
        stress[5] -= force_scalar[p] * dr2_4B(dr2,p,2,p,2);
    }
#else
    for (int p=0; p<6; p++)
    {
        stress[0] -= force_scalar[p] * dr[p*CHDIM+0] * dr[p*CHDIM+0];
        stress[1] -= force_scalar[p] * dr[p*CHDIM+0] * dr[p*CHDIM+1];
        stress[2] -= force_scalar[p] * dr[p*CHDIM+0] * dr[p*CHDIM+2];
        stress[3] -= force_scalar[p] * dr[p*CHDIM+1] * dr[p*CHDIM+1];
        stress[4] -= force_scalar[p] * dr[p*CHDIM+1] * dr[p*CHDIM+2];
        stress[5] -= force_scalar[p] * dr[p*CHDIM+2] * dr[p*CHDIM+2];
    }
#endif

    for (int p=0; p<6; p++)
        force_scalar_in[p] = force_scalar[p];
}
#endif

static inline void chimes_accumulate_4b_force_stress_from_scalars(const std::vector<double> & dr, const double *fs, std::vector<double> & force, std::vector<double> & stress)
{
    // Runtime pair order:
    //   0 = ij
    //   1 = ik
    //   2 = il
    //   3 = jk
    //   4 = jl
    //   5 = kl

    // ij
    for (int a = 0; a < CHDIM; a++)
    {
        force[0*CHDIM+a] += fs[0] * dr[0*CHDIM+a];
        force[1*CHDIM+a] -= fs[0] * dr[0*CHDIM+a];
    }

    // ik
    for (int a = 0; a < CHDIM; a++)
    {
        force[0*CHDIM+a] += fs[1] * dr[1*CHDIM+a];
        force[2*CHDIM+a] -= fs[1] * dr[1*CHDIM+a];
    }

    // il
    for (int a = 0; a < CHDIM; a++)
    {
        force[0*CHDIM+a] += fs[2] * dr[2*CHDIM+a];
        force[3*CHDIM+a] -= fs[2] * dr[2*CHDIM+a];
    }

    // jk
    for (int a = 0; a < CHDIM; a++)
    {
        force[1*CHDIM+a] += fs[3] * dr[3*CHDIM+a];
        force[2*CHDIM+a] -= fs[3] * dr[3*CHDIM+a];
    }

    // jl
    for (int a = 0; a < CHDIM; a++)
    {
        force[1*CHDIM+a] += fs[4] * dr[4*CHDIM+a];
        force[3*CHDIM+a] -= fs[4] * dr[4*CHDIM+a];
    }

    // kl
    for (int a = 0; a < CHDIM; a++)
    {
        force[2*CHDIM+a] += fs[5] * dr[5*CHDIM+a];
        force[3*CHDIM+a] -= fs[5] * dr[5*CHDIM+a];
    }

    for (int p = 0; p < 6; p++)
    {
        const double *rp = &dr[p*CHDIM];

        stress[0] -= fs[p] * rp[0] * rp[0];
        stress[1] -= fs[p] * rp[0] * rp[1];
        stress[2] -= fs[p] * rp[0] * rp[2];
        stress[3] -= fs[p] * rp[1] * rp[1];
        stress[4] -= fs[p] * rp[1] * rp[2];
        stress[5] -= fs[p] * rp[2] * rp[2];
    }
}

#ifdef TABULATION
static inline bool chimes_triplet_dx_from_runtime_slot(int runtime_slot, const std::vector<double> & dx_trip_013, double & r)
{
    // dx_trip_013:
    //   [0] = ij, runtime slot 0
    //   [1] = ik, runtime slot 1
    //   [2] = jk, runtime slot 3
    if (runtime_slot == 0)
    {
        r = dx_trip_013[0];
        return true;
    }

    if (runtime_slot == 1)
    {
        r = dx_trip_013[1];
        return true;
    }

    if (runtime_slot == 3)
    {
        r = dx_trip_013[2];
        return true;
    }

    return false;
}

static inline bool chimes_runtime_slot_is_triplet_side(int runtime_slot)
{
    return runtime_slot == 0 || runtime_slot == 1 || runtime_slot == 3;
}

static inline bool chimes_runtime_slot_is_l_side(int runtime_slot)
{
    return runtime_slot == 2 || runtime_slot == 4 || runtime_slot == 5;
}
#endif


#ifdef TABULATION
// -----------------------------------------------------------------------------
// CP helpers (shared by CP-direct and CP-table paths)
// -----------------------------------------------------------------------------
const int * chimesFF::cp_canon_to_runtime(int idx, const std::vector<std::vector<int>> & canon_to_param, std::vector<std::array<int,6>> & cache)
{
    if (cache.size() != pair_int_quad_map.size())
    {
        std::array<int,6> unset;
        unset.fill(-1);
        cache.assign(pair_int_quad_map.size(), unset);
    }

    std::array<int,6> & c2r = cache[idx];

    if (c2r[0] < 0)
    {
        const int quadidx = atom_int_quad_map[idx];
        const std::vector<int> & mp = pair_int_quad_map[idx];

        int param_to_runtime[6];
        for (int r = 0; r < 6; r++)
            param_to_runtime[mp[r]] = r;

        for (int c = 0; c < 6; c++)
        {
            const int pslot = ((int)canon_to_param.size() > quadidx && (int)canon_to_param[quadidx].size() == 6)
                            ? canon_to_param[quadidx][c] : c;
            c2r[c] = param_to_runtime[pslot];
        }
    }
    return c2r.data();
}

void chimesFF::cp4_contract(const double * const X[6], const double * const D[6], int R, double & E, double dE[6])
{
    const double * __restrict x0 = X[0], * __restrict x1 = X[1], * __restrict x2 = X[2];
    const double * __restrict x3 = X[3], * __restrict x4 = X[4], * __restrict x5 = X[5];
    const double * __restrict d0 = D[0], * __restrict d1 = D[1], * __restrict d2 = D[2];
    const double * __restrict d3 = D[3], * __restrict d4 = D[4], * __restrict d5 = D[5];

    double e = 0, g0 = 0, g1 = 0, g2 = 0, g3 = 0, g4 = 0, g5 = 0;

    for (int q = 0; q < R; q++)
    {
        const double a01 = x0[q] * x1[q];
        const double a23 = x2[q] * x3[q];
        const double a45 = x4[q] * x5[q];
        const double a0123 = a01 * a23;
        const double a2345 = a23 * a45;
        const double a0145 = a01 * a45;

        e  += a0123 * a45;
        g0 += d0[q] * x1[q] * a2345;
        g1 += x0[q] * d1[q] * a2345;
        g2 += d2[q] * x3[q] * a0145;
        g3 += x2[q] * d3[q] * a0145;
        g4 += d4[q] * x5[q] * a0123;
        g5 += x4[q] * d5[q] * a0123;
    }

    E = e;
    dE[0] = g0; dE[1] = g1; dE[2] = g2; dE[3] = g3; dE[4] = g4; dE[5] = g5;
}
#endif

#ifdef TABULATION
bool chimesFF::prepare_4B_cp_tab_triplet_reuse(const std::vector<double> & dx_trip_013, const std::vector<int> & typ_idxs, chimes4BTmp & tmp, chimes4BTripletReuseTmp & reuse)
{
    reuse.clear();

    const int idx =
        typ_idxs[0]*natmtyps*natmtyps*natmtyps +
        typ_idxs[1]*natmtyps*natmtyps +
        typ_idxs[2]*natmtyps +
        typ_idxs[3];

    if (idx < 0 || idx >= (int)atom_int_quad_map.size())
        return false;

    const int quadidx = atom_int_quad_map[idx];

    if (quadidx < 0)
        return false;

    if ((int)tab_4b_cp_rank.size() <= quadidx || tab_4b_cp_rank[quadidx] <= 0)
        return false;

    if ((int)tab_4b_cp_canon_to_param.size() <= quadidx || (int)tab_4b_cp_canon_to_param[quadidx].size() != 6)
        return false;

    if ((int)pair_int_quad_map.size() <= idx || (int)pair_int_quad_map[idx].size() != 6)
        return false;

    std::vector<int> & mapped_pair_idx = pair_int_quad_map[idx];

    // Triplet-side 4B cutoff check:
    // runtime 0 = ij, runtime 1 = ik, runtime 3 = jk
    if (dx_trip_013[0] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[0]])
        return false;

    if (dx_trip_013[1] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[1]])
        return false;

    if (dx_trip_013[2] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[3]])
        return false;

    int param_to_runtime[6];

    for (int rslot = 0; rslot < 6; rslot++)
        param_to_runtime[mapped_pair_idx[rslot]] = rslot;

    int canon_to_runtime[6];

    for (int c = 0; c < 6; c++)
    {
        const int pslot = tab_4b_cp_canon_to_param[quadidx][c];
        canon_to_runtime[c] = param_to_runtime[pslot];
    }

    int left_canon[3];
    int right_canon[3];

    int nleft = 0;
    int nright = 0;

    for (int c = 0; c < 6; c++)
    {
        const int rslot = canon_to_runtime[c];

        if (chimes_runtime_slot_is_triplet_side(rslot))
        {
            if (nleft >= 3)
                return false;

            left_canon[nleft++] = c;
        }
        else if (chimes_runtime_slot_is_l_side(rslot))
        {
            if (nright >= 3)
                return false;

            right_canon[nright++] = c;
        }
        else
        {
            return false;
        }
    }

    if (nleft != 3 || nright != 3)
        return false;

    const int R = tab_4b_cp_rank[quadidx];

    tmp.resize_cp_rank(R);

    double *X[3] =
    {
        tmp.cp_val[0].data(),
        tmp.cp_val[1].data(),
        tmp.cp_val[2].data()
    };

    double *D[3] =
    {
        tmp.cp_der[0].data(),
        tmp.cp_der[1].data(),
        tmp.cp_der[2].data()
    };

    for (int a = 0; a < 3; a++)
    {
        const int c = left_canon[a];
        const int rslot = canon_to_runtime[c];

        double r;

        if (!chimes_triplet_dx_from_runtime_slot(rslot, dx_trip_013, r))
            return false;

        interpolateCP1DLinear(tab_4b_cp_slot[quadidx][c], r, X[a], D[a], chimes_4b_cutoff[quadidx][1][tab_4b_cp_canon_to_param[quadidx][c]]);
    }

    reuse.valid = true;
    reuse.use_svd3x3 = false;
    reuse.use_cp_tab = true;
    reuse.use_cp_direct = false;

    reuse.quadidx = quadidx;
    reuse.type_l_context = typ_idxs[3];
    reuse.rank = R;

    for (int a = 0; a < 3; a++)
    {
        reuse.left_runtime[a] = canon_to_runtime[left_canon[a]];
        reuse.right_runtime[a] = canon_to_runtime[right_canon[a]];
    }

    reuse.X.resize(R);
    reuse.X0.resize(R);
    reuse.X1.resize(R);
    reuse.X2.resize(R);

    for (int q = 0; q < R; q++)
    {
        const double x0 = X[0][q];
        const double x1 = X[1][q];
        const double x2 = X[2][q];

        const double d0 = D[0][q];
        const double d1 = D[1][q];
        const double d2 = D[2][q];

        reuse.X[q]  = x0 * x1 * x2;
        reuse.X0[q] = d0 * x1 * x2;
        reuse.X1[q] = x0 * d1 * x2;
        reuse.X2[q] = x0 * x1 * d2;
    }

    return true;
}
#endif

#ifdef TABULATION
void chimesFF::compute_4B_cp_tab_from_triplet_reuse(const std::vector<double> & dx, const std::vector<double> & dr, const std::vector<int> & typ_idxs, const chimes4BTripletReuseTmp & reuse, std::vector<double> & force, std::vector<double> & stress, double & energy, chimes4BTmp & tmp)
{
    if (!reuse.valid || !reuse.use_cp_tab)
        return;

    const int quadidx = reuse.quadidx;

    if (quadidx < 0)
        return;

    const int idx =
        typ_idxs[0]*natmtyps*natmtyps*natmtyps +
        typ_idxs[1]*natmtyps*natmtyps +
        typ_idxs[2]*natmtyps +
        typ_idxs[3];

    if (idx < 0 || idx >= (int)pair_int_quad_map.size())
        return;

    if ((int)pair_int_quad_map[idx].size() != 6)
        return;

    std::vector<int> & mapped_pair_idx = pair_int_quad_map[idx];

    for (int p = 0; p < 6; p++)
    {
        if (dx[p] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[p]])
            return;
    }

    const int R = reuse.rank;

    if (R <= 0)
        return;

    int param_to_runtime[6];

    for (int rslot = 0; rslot < 6; rslot++)
        param_to_runtime[mapped_pair_idx[rslot]] = rslot;

    int canon_to_runtime[6];
    int runtime_to_canon[6];

    for (int c = 0; c < 6; c++)
    {
        const int pslot = tab_4b_cp_canon_to_param[quadidx][c];
        const int rslot = param_to_runtime[pslot];

        canon_to_runtime[c] = rslot;
        runtime_to_canon[rslot] = c;
    }

    tmp.resize_cp_rank(R);

    double *Y[3] =
    {
        tmp.cp_val[0].data(),
        tmp.cp_val[1].data(),
        tmp.cp_val[2].data()
    };

    double *DY[3] =
    {
        tmp.cp_der[0].data(),
        tmp.cp_der[1].data(),
        tmp.cp_der[2].data()
    };

    for (int a = 0; a < 3; a++)
    {
        const int rslot = reuse.right_runtime[a];
        const int c = runtime_to_canon[rslot];

        interpolateCP1DLinear(tab_4b_cp_slot[quadidx][c], dx[rslot], Y[a], DY[a], chimes_4b_cutoff[quadidx][1][tab_4b_cp_canon_to_param[quadidx][c]]);
    }

    double dE_pair[6] =
    {
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    };

    double e4 = 0.0;
    double gl0 = 0.0, gl1 = 0.0, gl2 = 0.0;
    double gr0 = 0.0, gr1 = 0.0, gr2 = 0.0;

    {
        const double * __restrict LX  = reuse.X.data();
        const double * __restrict LX0 = reuse.X0.data();
        const double * __restrict LX1 = reuse.X1.data();
        const double * __restrict LX2 = reuse.X2.data();
        const double * __restrict y0p = Y[0];
        const double * __restrict y1p = Y[1];
        const double * __restrict y2p = Y[2];
        const double * __restrict d0p = DY[0];
        const double * __restrict d1p = DY[1];
        const double * __restrict d2p = DY[2];

        for (int q = 0; q < R; q++)
        {
            const double y12   = y1p[q] * y2p[q];
            const double Rprod = y0p[q] * y12;
            const double L     = LX[q];

            e4  += L * Rprod;
            gl0 += LX0[q] * Rprod;
            gl1 += LX1[q] * Rprod;
            gl2 += LX2[q] * Rprod;

            const double Ly0 = L * y0p[q];
            gr0 += L * d0p[q] * y12;
            gr1 += Ly0 * d1p[q] * y2p[q];
            gr2 += Ly0 * y1p[q] * d2p[q];
        }
    }

    dE_pair[reuse.left_runtime[0]]  += gl0;
    dE_pair[reuse.left_runtime[1]]  += gl1;
    dE_pair[reuse.left_runtime[2]]  += gl2;
    dE_pair[reuse.right_runtime[0]] += gr0;
    dE_pair[reuse.right_runtime[1]] += gr1;
    dE_pair[reuse.right_runtime[2]] += gr2;

    energy += e4;

    double fs[6];

    for (int p = 0; p < 6; p++)
        fs[p] = dE_pair[p] / dx[p];

    chimes_accumulate_4b_force_stress_from_scalars(dr, fs, force, stress);
}
#endif

#ifdef TABULATION
void chimesFF::eval_4B_cp_direct_slot(int quadidx, int canon_slot, int runtime_slot, double r, const std::vector<int> & typ_idxs, const std::vector<int> & mapped_pair_idx, chimes4BTmp & tmp, double *X, double *D)
{
    const int R = tab_4b_cp_direct_rank[quadidx];

    for (int q = 0; q < R; q++)
    {
        X[q] = 0.0;
        D[q] = 0.0;
    }

    if (canon_slot < 0 || canon_slot >= 6)
        return;

    if (runtime_slot < 0 || runtime_slot >= 6)
        return;

    int pair_type = -1;

    if (runtime_slot == 0)
        pair_type = atom_int_pair_map[typ_idxs[0]*natmtyps + typ_idxs[1]];
    else if (runtime_slot == 1)
        pair_type = atom_int_pair_map[typ_idxs[0]*natmtyps + typ_idxs[2]];
    else if (runtime_slot == 2)
        pair_type = atom_int_pair_map[typ_idxs[0]*natmtyps + typ_idxs[3]];
    else if (runtime_slot == 3)
        pair_type = atom_int_pair_map[typ_idxs[1]*natmtyps + typ_idxs[2]];
    else if (runtime_slot == 4)
        pair_type = atom_int_pair_map[typ_idxs[1]*natmtyps + typ_idxs[3]];
    else if (runtime_slot == 5)
        pair_type = atom_int_pair_map[typ_idxs[2]*natmtyps + typ_idxs[3]];

    if (pair_type < 0)
        return;

    const int pslot = mapped_pair_idx[runtime_slot];

    const double rmin = chimes_4b_cutoff[quadidx][0][pslot];
    const double rmax = chimes_4b_cutoff[quadidx][1][pslot];

    const int order = tab_4b_cp_direct_orders[quadidx][canon_slot];

    std::vector<double> *Tn_ptr[6] =
    {
        &tmp.Tn_ij,
        &tmp.Tn_ik,
        &tmp.Tn_il,
        &tmp.Tn_jk,
        &tmp.Tn_jl,
        &tmp.Tn_kl
    };

    std::vector<double> *Tnd_ptr[6] =
    {
        &tmp.Tnd_ij,
        &tmp.Tnd_ik,
        &tmp.Tnd_il,
        &tmp.Tnd_jk,
        &tmp.Tnd_jl,
        &tmp.Tnd_kl
    };

    std::vector<double> &Tn  = *Tn_ptr[canon_slot];
    std::vector<double> &Tnd = *Tnd_ptr[canon_slot];

    if ((int)Tn.size() < order + 1)
        Tn.resize(order + 1);

    if ((int)Tnd.size() < order + 1)
        Tnd.resize(order + 1);

    set_cheby_polys(Tn, Tnd, r, morse_var[pair_type], rmin, rmax, order);

    double fcut;
    double fcutderiv;

    get_fcut(r, rmax, fcut, fcutderiv);

    const std::vector<chimes_tab_real> &A =
        tab_4b_cp_direct_factor[quadidx][canon_slot];

    for (int p = 0; p <= order; p++)
    {
        const double G =
            fcut * Tn[p];

        const double dG =
            fcutderiv * Tn[p] +
            fcut * Tnd[p];

        const size_t off = (size_t)p * (size_t)R;

        for (int q = 0; q < R; q++)
        {
            const double a = (double)A[off + (size_t)q];

            X[q] += a * G;
            D[q] += a * dG;
        }
    }
}
#endif

#ifdef TABULATION
bool chimesFF::prepare_4B_cp_direct_triplet_reuse(const std::vector<double> & dx_trip_013, const std::vector<int> & typ_idxs, chimes4BTmp & tmp, chimes4BTripletReuseTmp & reuse)
{
    reuse.clear();

    const int idx =
        typ_idxs[0]*natmtyps*natmtyps*natmtyps +
        typ_idxs[1]*natmtyps*natmtyps +
        typ_idxs[2]*natmtyps +
        typ_idxs[3];

    if (idx < 0 || idx >= (int)atom_int_quad_map.size())
        return false;

    const int quadidx = atom_int_quad_map[idx];

    if (quadidx < 0)
        return false;

    if ((int)tab_4b_cp_direct_rank.size() <= quadidx || tab_4b_cp_direct_rank[quadidx] <= 0)
        return false;

    if ((int)tab_4b_cp_direct_canon_to_param.size() <= quadidx || (int)tab_4b_cp_direct_canon_to_param[quadidx].size() != 6)
        return false;

    if ((int)tab_4b_cp_direct_orders.size() <= quadidx || (int)tab_4b_cp_direct_orders[quadidx].size() != 6)
        return false;

    if ((int)tab_4b_cp_direct_factor.size() <= quadidx || (int)tab_4b_cp_direct_factor[quadidx].size() != 6)
        return false;

    if ((int)pair_int_quad_map.size() <= idx || (int)pair_int_quad_map[idx].size() != 6)
        return false;

    std::vector<int> & mapped_pair_idx = pair_int_quad_map[idx];

    // Triplet-side 4B cutoff check.
    if (dx_trip_013[0] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[0]])
        return false;

    if (dx_trip_013[1] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[1]])
        return false;

    if (dx_trip_013[2] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[3]])
        return false;

    int param_to_runtime[6];

    for (int rslot = 0; rslot < 6; rslot++)
        param_to_runtime[mapped_pair_idx[rslot]] = rslot;

    int canon_to_runtime[6];

    for (int c = 0; c < 6; c++)
    {
        const int pslot = tab_4b_cp_direct_canon_to_param[quadidx][c];
        canon_to_runtime[c] = param_to_runtime[pslot];
    }

    int left_canon[3];
    int right_canon[3];

    int nleft = 0;
    int nright = 0;

    for (int c = 0; c < 6; c++)
    {
        const int rslot = canon_to_runtime[c];

        if (chimes_runtime_slot_is_triplet_side(rslot))
        {
            if (nleft >= 3)
                return false;

            left_canon[nleft++] = c;
        }
        else if (chimes_runtime_slot_is_l_side(rslot))
        {
            if (nright >= 3)
                return false;

            right_canon[nright++] = c;
        }
        else
        {
            return false;
        }
    }

    if (nleft != 3 || nright != 3)
        return false;

    const int R = tab_4b_cp_direct_rank[quadidx];

    tmp.resize_cp_rank(R);

    double *X[3] =
    {
        tmp.cp_val[0].data(),
        tmp.cp_val[1].data(),
        tmp.cp_val[2].data()
    };

    double *D[3] =
    {
        tmp.cp_der[0].data(),
        tmp.cp_der[1].data(),
        tmp.cp_der[2].data()
    };

    for (int a = 0; a < 3; a++)
    {
        const int c = left_canon[a];
        const int rslot = canon_to_runtime[c];

        double r;

        if (!chimes_triplet_dx_from_runtime_slot(rslot, dx_trip_013, r))
            return false;

        eval_4B_cp_direct_slot(quadidx, c, rslot, r, typ_idxs, mapped_pair_idx, tmp, X[a], D[a]);
    }

    reuse.valid = true;
    reuse.use_svd3x3 = false;
    reuse.use_cp_tab = false;
    reuse.use_cp_direct = true;

    reuse.quadidx = quadidx;
    reuse.type_l_context = typ_idxs[3];
    reuse.rank = R;

    for (int a = 0; a < 3; a++)
    {
        reuse.left_runtime[a] = canon_to_runtime[left_canon[a]];
        reuse.right_runtime[a] = canon_to_runtime[right_canon[a]];
    }

    reuse.X.resize(R);
    reuse.X0.resize(R);
    reuse.X1.resize(R);
    reuse.X2.resize(R);

    for (int q = 0; q < R; q++)
    {
        const double x0 = X[0][q];
        const double x1 = X[1][q];
        const double x2 = X[2][q];

        const double d0 = D[0][q];
        const double d1 = D[1][q];
        const double d2 = D[2][q];

        reuse.X[q]  = x0 * x1 * x2;
        reuse.X0[q] = d0 * x1 * x2;
        reuse.X1[q] = x0 * d1 * x2;
        reuse.X2[q] = x0 * x1 * d2;
    }

    return true;
}
#endif

#ifdef TABULATION
void chimesFF::compute_4B_cp_direct_from_triplet_reuse(const std::vector<double> & dx, const std::vector<double> & dr, const std::vector<int> & typ_idxs, const chimes4BTripletReuseTmp & reuse, std::vector<double> & force, std::vector<double> & stress, double & energy, chimes4BTmp & tmp)
{
    if (!reuse.valid || !reuse.use_cp_direct)
        return;

    const int quadidx = reuse.quadidx;

    if (quadidx < 0)
        return;

    const int idx =
        typ_idxs[0]*natmtyps*natmtyps*natmtyps +
        typ_idxs[1]*natmtyps*natmtyps +
        typ_idxs[2]*natmtyps +
        typ_idxs[3];

    if (idx < 0 || idx >= (int)pair_int_quad_map.size())
        return;

    if ((int)pair_int_quad_map[idx].size() != 6)
        return;

    std::vector<int> & mapped_pair_idx = pair_int_quad_map[idx];

    for (int p = 0; p < 6; p++)
    {
        if (dx[p] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[p]])
            return;
    }

    const int R = reuse.rank;

    if (R <= 0)
        return;

    int param_to_runtime[6];

    for (int rslot = 0; rslot < 6; rslot++)
        param_to_runtime[mapped_pair_idx[rslot]] = rslot;

    int canon_to_runtime[6];
    int runtime_to_canon[6];

    for (int c = 0; c < 6; c++)
    {
        const int pslot = tab_4b_cp_direct_canon_to_param[quadidx][c];
        const int rslot = param_to_runtime[pslot];

        canon_to_runtime[c] = rslot;
        runtime_to_canon[rslot] = c;
    }

    tmp.resize_cp_rank(R);

    double *Y[3] =
    {
        tmp.cp_val[0].data(),
        tmp.cp_val[1].data(),
        tmp.cp_val[2].data()
    };

    double *DY[3] =
    {
        tmp.cp_der[0].data(),
        tmp.cp_der[1].data(),
        tmp.cp_der[2].data()
    };

    for (int a = 0; a < 3; a++)
    {
        const int rslot = reuse.right_runtime[a];
        const int c = runtime_to_canon[rslot];

        eval_4B_cp_direct_slot(quadidx, c, rslot, dx[rslot], typ_idxs, mapped_pair_idx, tmp, Y[a], DY[a]);
    }

    double dE_pair[6] =
    {
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    };

    double e4 = 0.0;
    double gl0 = 0.0, gl1 = 0.0, gl2 = 0.0;
    double gr0 = 0.0, gr1 = 0.0, gr2 = 0.0;

    {
        const double * __restrict LX  = reuse.X.data();
        const double * __restrict LX0 = reuse.X0.data();
        const double * __restrict LX1 = reuse.X1.data();
        const double * __restrict LX2 = reuse.X2.data();
        const double * __restrict y0p = Y[0];
        const double * __restrict y1p = Y[1];
        const double * __restrict y2p = Y[2];
        const double * __restrict d0p = DY[0];
        const double * __restrict d1p = DY[1];
        const double * __restrict d2p = DY[2];

        for (int q = 0; q < R; q++)
        {
            const double y12   = y1p[q] * y2p[q];
            const double Rprod = y0p[q] * y12;
            const double L     = LX[q];

            e4  += L * Rprod;
            gl0 += LX0[q] * Rprod;
            gl1 += LX1[q] * Rprod;
            gl2 += LX2[q] * Rprod;

            const double Ly0 = L * y0p[q];
            gr0 += L * d0p[q] * y12;
            gr1 += Ly0 * d1p[q] * y2p[q];
            gr2 += Ly0 * y1p[q] * d2p[q];
        }
    }

    dE_pair[reuse.left_runtime[0]]  += gl0;
    dE_pair[reuse.left_runtime[1]]  += gl1;
    dE_pair[reuse.left_runtime[2]]  += gl2;
    dE_pair[reuse.right_runtime[0]] += gr0;
    dE_pair[reuse.right_runtime[1]] += gr1;
    dE_pair[reuse.right_runtime[2]] += gr2;

    energy += e4;

    double fs[6];

    for (int p = 0; p < 6; p++)
        fs[p] = dE_pair[p] / dx[p];

    chimes_accumulate_4b_force_stress_from_scalars(dr, fs, force, stress);
}
#endif

#ifdef TABULATION
void chimesFF::compute_4B_cp_direct(const std::vector<double> & dx, const std::vector<double> & dr, const std::vector<int> & typ_idxs, std::vector<double> & force, std::vector<double> & stress, double & energy, chimes4BTmp & tmp)
{
    std::vector<double> dummy_force_scalar(6);

    compute_4B_cp_direct(dx, dr, typ_idxs, force, stress, energy, tmp, dummy_force_scalar);
}
#endif

#ifdef TABULATION
void chimesFF::compute_4B_cp_direct(const std::vector<double> & dx, const std::vector<double> & dr, const std::vector<int> & typ_idxs, std::vector<double> & force, std::vector<double> & stress, double & energy, chimes4BTmp & tmp, std::vector<double> & force_scalar_in)
{
    const int npairs = 6;

    const int idx =
        typ_idxs[0] * natmtyps * natmtyps * natmtyps +
        typ_idxs[1] * natmtyps * natmtyps +
        typ_idxs[2] * natmtyps +
        typ_idxs[3];

    const int quadidx = atom_int_quad_map[idx];

    if (quadidx < 0)
        return;

    if ((int)tab_4b_cp_direct_rank.size() <= quadidx || tab_4b_cp_direct_rank[quadidx] <= 0)
    {
#ifdef FINGERPRINT
        vector<vector<double>> dummy_clusters_4b;
        compute_4B(dx, dr, typ_idxs, force, stress, energy, tmp, force_scalar_in, dummy_clusters_4b, false);
#else
        compute_4B(dx, dr, typ_idxs, force, stress, energy, tmp, force_scalar_in);
#endif
        return;
    }

    std::vector<int> & mapped_pair_idx = pair_int_quad_map[idx];

    // Full 4B cutoff check in runtime slot order.
    for (int rslot = 0; rslot < npairs; rslot++)
    {
        const int pslot = mapped_pair_idx[rslot];

        if (dx[rslot] >= chimes_4b_cutoff[quadidx][1][pslot])
            return;
    }

    const int R = tab_4b_cp_direct_rank[quadidx];

    /*
     * Runtime pair slots:
     *   0 = ij
     *   1 = ik
     *   2 = il
     *   3 = jk
     *   4 = jl
     *   5 = kl
     *
     * mapped_pair_idx[rslot] = parameter pair slot.
     */
    // Canonical CP slot -> runtime slot (cached per atom-type tuple).
    const int *canon_to_runtime = cp_canon_to_runtime(idx, tab_4b_cp_direct_canon_to_param, tab_4b_cp_direct_c2r_cache);

    /*
     * Runtime pair type indices.
     */
    int pair_type_runtime[6];

    pair_type_runtime[0] =
        atom_int_pair_map[typ_idxs[0] * natmtyps + typ_idxs[1]];

    pair_type_runtime[1] =
        atom_int_pair_map[typ_idxs[0] * natmtyps + typ_idxs[2]];

    pair_type_runtime[2] =
        atom_int_pair_map[typ_idxs[0] * natmtyps + typ_idxs[3]];

    pair_type_runtime[3] =
        atom_int_pair_map[typ_idxs[1] * natmtyps + typ_idxs[2]];

    pair_type_runtime[4] =
        atom_int_pair_map[typ_idxs[1] * natmtyps + typ_idxs[3]];

    pair_type_runtime[5] =
        atom_int_pair_map[typ_idxs[2] * natmtyps + typ_idxs[3]];

    /*
     * Scratch:
     *
     * tmp.cp_val[c][q] = X_c(q)
     * tmp.cp_der[c][q] = dX_c(q)/dr_runtime
     */
    tmp.resize_cp_rank(R);

    double *X[6] =
    {
        tmp.cp_val[0].data(),
        tmp.cp_val[1].data(),
        tmp.cp_val[2].data(),
        tmp.cp_val[3].data(),
        tmp.cp_val[4].data(),
        tmp.cp_val[5].data()
    };

    double *D[6] =
    {
        tmp.cp_der[0].data(),
        tmp.cp_der[1].data(),
        tmp.cp_der[2].data(),
        tmp.cp_der[3].data(),
        tmp.cp_der[4].data(),
        tmp.cp_der[5].data()
    };

    /*
     * Reuse chimes4BTmp polynomial buffers for the six canonical slots.
     */
    std::vector<double> *Tn_ptr[6] =
    {
        &tmp.Tn_ij,
        &tmp.Tn_ik,
        &tmp.Tn_il,
        &tmp.Tn_jk,
        &tmp.Tn_jl,
        &tmp.Tn_kl
    };

    std::vector<double> *Tnd_ptr[6] =
    {
        &tmp.Tnd_ij,
        &tmp.Tnd_ik,
        &tmp.Tnd_il,
        &tmp.Tnd_jk,
        &tmp.Tnd_jl,
        &tmp.Tnd_kl
    };

    /*
     * For each canonical CP slot:
     *   1. find corresponding runtime distance
     *   2. build Chebyshev basis and derivative
     *   3. project through CP factor matrix
     */
    for (int c = 0; c < 6; c++)
    {
        const int rslot = canon_to_runtime[c];
        const int pslot = mapped_pair_idx[rslot];

        const int pair_type = pair_type_runtime[rslot];

        const double r = dx[rslot];

        const double rmin = chimes_4b_cutoff[quadidx][0][pslot];
        const double rmax = chimes_4b_cutoff[quadidx][1][pslot];

        const int order = tab_4b_cp_direct_orders[quadidx][c];

        std::vector<double> &Tn  = *Tn_ptr[c];
        std::vector<double> &Tnd = *Tnd_ptr[c];

        if ((int)Tn.size() < order + 1)
            Tn.resize(order + 1);

        if ((int)Tnd.size() < order + 1)
            Tnd.resize(order + 1);

        set_cheby_polys(Tn, Tnd, r, morse_var[pair_type], rmin, rmax, order);

        double fcut;
        double fcutderiv;

        get_fcut(r, rmax, fcut, fcutderiv);

        for (int q = 0; q < R; q++)
        {
            X[c][q] = 0.0;
            D[c][q] = 0.0;
        }

        const std::vector<chimes_tab_real> &A =
            tab_4b_cp_direct_factor[quadidx][c];

        for (int p = 0; p <= order; p++)
        {
            const double G =
                fcut * Tn[p];

            const double dG =
                fcutderiv * Tn[p] +
                fcut * Tnd[p];

            const size_t off = (size_t)p * (size_t)R;

            for (int q = 0; q < R; q++)
            {
                const double a = (double)A[off + (size_t)q];

                X[c][q] += a * G;
                D[c][q] += a * dG;
            }
        }
    }

    /*
     * CP energy and canonical pair-distance derivatives.
     */
    double e4 = 0.0;

    double dE_canon[6];

    cp4_contract(X, D, R, e4, dE_canon);

    energy += e4;

    /*
     * Map canonical derivatives back to runtime pair slots.
     */
    double dE_runtime[6] =
    {
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    };

    for (int c = 0; c < 6; c++)
    {
        const int rslot = canon_to_runtime[c];
        dE_runtime[rslot] = dE_canon[c];
    }

    double force_scalar[6];

    for (int rslot = 0; rslot < 6; rslot++)
        force_scalar[rslot] = dE_runtime[rslot] / dx[rslot];

    chimes_accumulate_4b_force_stress_from_scalars(dr, force_scalar, force, stress);

    for (int rslot = 0; rslot < 6; rslot++)
        force_scalar_in[rslot] = force_scalar[rslot];
}
#endif

#ifdef TABULATION
void chimesFF::read_4B_cp_meta(string meta_file, int quadidx)
{
    ifstream in(meta_file);

    if (!in.is_open())
    {
        cout << "ERROR: Could not open 4B CP metadata file: "
             << meta_file << endl;
        exit(0);
    }

    if ((int)tab_4b_cp_rank.size() <= quadidx)
    {
        tab_4b_cp_rank.resize(quadidx+1, 0);
        tab_4b_cp_canon_to_param.resize(quadidx+1);
        tab_4b_cp_canonical_pair_types.resize(quadidx+1);
        tab_4b_cp_slot.resize(quadidx+1);
    }

    if ((int)tab_4b_cp_slot[quadidx].size() != 6)
        tab_4b_cp_slot[quadidx].resize(6);

    string line;
    vector<string> items;

    int rank_read = -1;
    vector<int> canon_to_param;
    vector<string> canonical_pair_types;

    while (getline(in, line))
    {
        int n = split_line(line, items);
        if (n == 0)
            continue;

        if (items[0] == "rank")
        {
            rank_read = stoi(items[1]);
        }
        else if (items[0] == "canon_to_param")
        {
            canon_to_param.clear();
            for (int i=1; i<n; i++)
                canon_to_param.push_back(stoi(items[i]));
        }
        else if (items[0] == "pair_types_canonical" || items[0] == "canonical_pair_types")
        {
            canonical_pair_types.clear();
            for (int i=1; i<n; i++)
                canonical_pair_types.push_back(items[i]);
        }
    }

    in.close();

    if (rank_read <= 0)
    {
        cout << "ERROR: Invalid or missing CP rank in "
             << meta_file << endl;
        exit(0);
    }

    if ((int)canon_to_param.size() != 6)
    {
        cout << "ERROR: Missing or invalid canon_to_param in "
             << meta_file << endl;
        exit(0);
    }

    tab_4b_cp_rank[quadidx] = rank_read;
    tab_4b_cp_canon_to_param[quadidx] = canon_to_param;
    tab_4b_cp_canonical_pair_types[quadidx] = canonical_pair_types;

    if (rank == 0)
    {
        cout << "chimesFF: Read 4B CP metadata for quad type "
             << quadidx << endl;
        cout << "chimesFF: \trank = " << rank_read << endl;
        cout << "chimesFF: \tcanon_to_param:";
        for (int i=0; i<6; i++)
            cout << " " << canon_to_param[i];
        cout << endl;
    }
}
#endif
#ifdef TABULATION
void chimesFF::read_4B_cp_tab(string data_file, int quadidx, int slot)
{
    ifstream in(data_file);

    if (!in.is_open())
    {
        cout << "ERROR: Could not open 4B CP slot table file: "
             << data_file << endl;
        exit(0);
    }

    if (slot < 0 || slot >= 6)
    {
        cout << "ERROR: CP slot index out of range: " << slot << endl;
        exit(0);
    }

    if ((int)tab_4b_cp_rank.size() <= quadidx || tab_4b_cp_rank[quadidx] <= 0)
    {
        cout << "ERROR: Must read CP metadata before CP data file for quad type "
             << quadidx << endl;
        exit(0);
    }

    if ((int)tab_4b_cp_slot.size() <= quadidx)
        tab_4b_cp_slot.resize(quadidx+1);

    if ((int)tab_4b_cp_slot[quadidx].size() != 6)
        tab_4b_cp_slot[quadidx].resize(6);

    const int Q = tab_4b_cp_rank[quadidx];

    string line;
    vector<string> items;

    line = get_next_line(in);
    int nrows = stoi(line);

    if (nrows < 2)
    {
        cout << "ERROR: CP slot table must contain at least two rows: "
             << data_file << endl;
        exit(0);
    }

    CP1DTable &tab = tab_4b_cp_slot[quadidx][slot];

    tab.rank = Q;
    tab.ngrid = nrows;

    tab.vd.resize((size_t)nrows * (size_t)(2*Q));

    for (int row=0; row<nrows; row++)
    {
        line = get_next_line(in);
        int n = split_line(line, items);

        int expected = 1 + 2*Q;

        if (n != expected)
        {
            cout << "ERROR: Expected " << expected
                 << " entries in CP slot table row, got " << n << endl;
            cout << "File: " << data_file << endl;
            cout << "Line: " << line << endl;
            exit(0);
        }

        double x = stod(items[0]);

        if (row == 0)
            tab.r0 = x;

        if (row == 1)
            tab.dr = x - tab.r0;

        size_t off = (size_t)row * (size_t)(2*Q);

        // Row layout in the file: r  val[0..Q-1]  der[0..Q-1]
        for (int q=0; q<2*Q; q++)
            tab.vd[off+q] = static_cast<chimes_tab_real>(stod(items[1 + q]));
    }

    in.close();

    if (tab.dr <= 0.0)
    {
        cout << "ERROR: Invalid CP grid spacing in "
             << data_file << endl;
        exit(0);
    }

    tab.invdr = 1.0 / tab.dr;

    if (rank == 0)
    {
        cout << "chimesFF: Read 4B CP slot table for quad type "
             << quadidx << ", slot " << slot << endl;
        cout << "chimesFF: \tfile  = " << data_file << endl;
        cout << "chimesFF: \tngrid = " << nrows << endl;
        cout << "chimesFF: \trank  = " << Q << endl;
    }
}
#endif
#ifdef TABULATION
void chimesFF::interpolateCP1DLinear(const CP1DTable &tab, double rquery, double *val, double *der, double rc)
{
    cp1d_eval_range(tab, rquery, rc, 0, tab.rank, val, der);
}

void chimesFF::cp1d_eval_range(const CP1DTable &tab, double rquery, double rc, int q0, int q1, double *val, double *der)
{
    // Cubic Hermite interpolation from tabulated values and r-derivatives
    // (C1 continuous; the returned derivative is the exact derivative of the
    // returned value, so forces stay consistent with energies).
    //
    // Below the first grid point (= the slot's inner cutoff when the table is
    // generated with util/4B_files/CPD_New/cp_fit.py) the function is continued
    // exactly like chimesFF::set_polys_out_of_range does for the polynomials:
    //   X(r)  = X(r0) + s (exp((r-r0)/s) - 1) X'(r0),   X'(r) = exp((r-r0)/s) X'(r0)
    // with s = inner_smooth_distance.  This is exact whenever fcut == 1 near
    // the inner cutoff (all Tersoff-cutoff models).

    const int Q = tab.rank;
    const int ngrid = tab.ngrid;

    const double s = (rquery - tab.r0) * tab.invdr;

    int i = (int)s;
    bool below = false;

    if (s < 0.0)
    {
        i = 0;
        below = true;
    }
    if (i > ngrid - 2)
        i = ngrid - 2;

    const chimes_tab_real * __restrict R0 = tab.vd.data() + (size_t)i * (size_t)(2*Q);
    const chimes_tab_real * __restrict R1 = R0 + 2*Q;

    if (below)
    {
        const double sm   = inner_smooth_distance;
        const double damp = exp((rquery - tab.r0) / sm);
        const double a    = sm * (damp - 1.0);

        // The table holds g(r) = fcut(r) p(r).  chimesFF continues the
        // polynomial part p below the inner cutoff and multiplies by fcut at
        // the actual r, so undo fcut at r0 first when it is not 1 there
        // (cubic cutoff; for Tersoff fcut(r0) = 1 and this reduces to the
        // plain continuation).
        double f0 = 1.0, fd0 = 0.0, f = 1.0, fd = 0.0;
        if (rc > tab.r0)
        {
            get_fcut(tab.r0, rc, f0, fd0);
            get_fcut(rquery, rc, f, fd);
        }
        if (f0 != 1.0 || fd0 != 0.0)
        {
            const double inv_f0 = 1.0 / f0;
            for (int q = q0; q < q1; q++)
            {
                const double p0  = (double)R0[q] * inv_f0;
                const double pd0 = ((double)R0[Q + q] - fd0 * p0) * inv_f0;
                const double p   = p0 + a * pd0;
                val[q - q0] = f * p;
                der[q - q0] = fd * p + f * damp * pd0;
            }
            return;
        }
        for (int q = q0; q < q1; q++)
        {
            val[q - q0] = (double)R0[q] + a * (double)R0[Q + q];
            der[q - q0] = damp * (double)R0[Q + q];
        }
        return;
    }

    double t = s - i;
    if (t > 1.0)
        t = 1.0;

    const double h    = tab.dr;
    const double invh = tab.invdr;

    const double t2 = t * t;
    const double t3 = t2 * t;

    const double h00 =  2.0*t3 - 3.0*t2 + 1.0;
    const double h10 = (t3 - 2.0*t2 + t) * h;
    const double h01 = -2.0*t3 + 3.0*t2;
    const double h11 = (t3 - t2) * h;

    const double g00 = ( 6.0*t2 - 6.0*t) * invh;
    const double g10 =   3.0*t2 - 4.0*t + 1.0;
    const double g01 = -g00;
    const double g11 =   3.0*t2 - 2.0*t;

    for (int q = q0; q < q1; q++)
    {
        const double y0 = (double)R0[q];
        const double m0 = (double)R0[Q + q];
        const double y1 = (double)R1[q];
        const double m1 = (double)R1[Q + q];

        val[q - q0] = h00*y0 + h10*m0 + h01*y1 + h11*m1;
        der[q - q0] = g00*y0 + g10*m0 + g01*y1 + g11*m1;
    }
}
#endif
#ifdef TABULATION
void chimesFF::compute_4B_cp_tab(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes4BTmp & tmp)
{
    vector<double> dummy_force_scalar(6);

    compute_4B_cp_tab(dx, dr, typ_idxs, force, stress, energy, tmp, dummy_force_scalar);
}
#endif
#ifdef TABULATION
void chimesFF::compute_4B_cp_tab(const vector<double> & dx, const vector<double> & dr, const vector<int> & typ_idxs, vector<double> & force, vector<double> & stress, double & energy, chimes4BTmp & tmp, vector<double> & force_scalar_in)
{
    const int npairs = 6;

    const int idx = typ_idxs[0]*natmtyps*natmtyps*natmtyps
                  + typ_idxs[1]*natmtyps*natmtyps
                  + typ_idxs[2]*natmtyps
                  + typ_idxs[3];

    const int quadidx = atom_int_quad_map[idx];

    if (quadidx < 0)
        return;

    if ((int)tab_4b_cp_rank.size() <= quadidx || tab_4b_cp_rank[quadidx] <= 0)
    {
#ifdef FINGERPRINT
        vector<vector<double>> dummy_clusters_4b;
        compute_4B(dx, dr, typ_idxs, force, stress, energy, tmp, force_scalar_in, dummy_clusters_4b, false);
#else
        compute_4B(dx, dr, typ_idxs, force, stress, energy, tmp, force_scalar_in);
#endif
        return;
    }

    vector<int> &mapped_pair_idx = pair_int_quad_map[idx];

    // Full 4B cutoff check.
    for (int p=0; p<npairs; p++)
    {
        if (dx[p] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[p]])
            return;
    }

    // Canonical-to-runtime map (cached per atom-type tuple).
    const int *canon_to_runtime = cp_canon_to_runtime(idx, tab_4b_cp_canon_to_param, tab_4b_cp_c2r_cache);

    const int Q = tab_4b_cp_rank[quadidx];

    tmp.resize_cp_rank(Q);

    double *X[6] =
    {
        tmp.cp_val[0].data(),
        tmp.cp_val[1].data(),
        tmp.cp_val[2].data(),
        tmp.cp_val[3].data(),
        tmp.cp_val[4].data(),
        tmp.cp_val[5].data()
    };

    double *D[6] =
    {
        tmp.cp_der[0].data(),
        tmp.cp_der[1].data(),
        tmp.cp_der[2].data(),
        tmp.cp_der[3].data(),
        tmp.cp_der[4].data(),
        tmp.cp_der[5].data()
    };

    // Interpolate all six canonical slot tables.
    for (int c=0; c<6; c++)
    {
        int rslot = canon_to_runtime[c];

        interpolateCP1DLinear(tab_4b_cp_slot[quadidx][c], dx[rslot], X[c], D[c], chimes_4b_cutoff[quadidx][1][tab_4b_cp_canon_to_param[quadidx][c]]);
    }

    double e4 = 0.0;

    double dE_canon[6];

    cp4_contract(X, D, Q, e4, dE_canon);

    energy += e4;

    double dE_pair[6] =
    {
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    };

    for (int c=0; c<6; c++)
        dE_pair[canon_to_runtime[c]] = dE_canon[c];

    double force_scalar[6];

    for (int p=0; p<6; p++)
        force_scalar[p] = dE_pair[p] / dx[p];

    chimes_accumulate_4b_force_stress_from_scalars(dr, force_scalar, force, stress);

    for (int p=0; p<6; p++)
        force_scalar_in[p] = force_scalar[p];
}
#endif


bool chimesFF::prepare_4B_triplet_reuse(const std::vector<double> & dx_trip_013, const std::vector<int> & typ_idxs, chimes4BTmp & tmp, chimes4BTripletReuseTmp & reuse)
{
    reuse.clear();

    // dx_trip_013:
    //   [0] = rij
    //   [1] = rik
    //   [2] = rjk
    //
    // typ_idxs:
    //   [0] = type i
    //   [1] = type j
    //   [2] = type k
    //   [3] = type l context

    const int idx =
        typ_idxs[0]*natmtyps*natmtyps*natmtyps +
        typ_idxs[1]*natmtyps*natmtyps +
        typ_idxs[2]*natmtyps +
        typ_idxs[3];

    const int quadidx = atom_int_quad_map[idx];

    if (quadidx < 0)
        return false;

    std::vector<int> & mapped_pair_idx = pair_int_quad_map[idx];

    // Check triplet-side 4B cutoffs only.
    //
    // Runtime pair slots:
    //   0 = ij
    //   1 = ik
    //   3 = jk
    if (dx_trip_013[0] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[0]])
        return false;

    if (dx_trip_013[1] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[1]])
        return false;

    if (dx_trip_013[2] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[3]])
        return false;

#ifdef TABULATION
    // Preserve runtime evaluator precedence:
    //   cp_direct > cp > svd4x2 > svd3x3 > direct
    //
    // If a CP representation exists for this quad type, either prepare CP
    // reuse or decline reuse. Do not fall through to another tabulation mode.
    if (tabulate_4B_cp_direct && (int)tab_4b_cp_direct_rank.size() > quadidx && tab_4b_cp_direct_rank[quadidx] > 0)
    {
        return prepare_4B_cp_direct_triplet_reuse(dx_trip_013, typ_idxs, tmp, reuse);
    }

    if (tabulate_4B_cp && (int)tab_4b_cp_rank.size() > quadidx && tab_4b_cp_rank[quadidx] > 0)
    {
        return prepare_4B_cp_tab_triplet_reuse(dx_trip_013, typ_idxs, tmp, reuse);
    }
#endif

#ifdef TABULATION
    // Fast path for 1,2,4 SVD3x3 triplet-star tables.
    if (tabulate_4B_svd3x3 && (int)tab_4b_svd3x3_rank.size() > quadidx && tab_4b_svd3x3_rank[quadidx] > 0)
    {
        int param_to_runtime[6];

        for (int r = 0; r < 6; r++)
            param_to_runtime[mapped_pair_idx[r]] = r;

        int canon_to_runtime[6];

        for (int c = 0; c < 6; c++)
        {
            int pslot;

            if ((int)tab_4b_svd3x3_canon_to_param[quadidx].size() == 6)
                pslot = tab_4b_svd3x3_canon_to_param[quadidx][c];
            else
                pslot = c;

            canon_to_runtime[c] = param_to_runtime[pslot];
        }

        int left_dims[3]  = {0, 1, 3};
        int right_dims[3] = {2, 4, 5};

        if ((int)tab_4b_svd3x3_left_dims.size() > quadidx && (int)tab_4b_svd3x3_left_dims[quadidx].size() == 3)
        {
            left_dims[0] = tab_4b_svd3x3_left_dims[quadidx][0];
            left_dims[1] = tab_4b_svd3x3_left_dims[quadidx][1];
            left_dims[2] = tab_4b_svd3x3_left_dims[quadidx][2];
        }

        if ((int)tab_4b_svd3x3_right_dims.size() > quadidx && (int)tab_4b_svd3x3_right_dims[quadidx].size() == 3)
        {
            right_dims[0] = tab_4b_svd3x3_right_dims[quadidx][0];
            right_dims[1] = tab_4b_svd3x3_right_dims[quadidx][1];
            right_dims[2] = tab_4b_svd3x3_right_dims[quadidx][2];
        }

        const int lr0 = canon_to_runtime[left_dims[0]];
        const int lr1 = canon_to_runtime[left_dims[1]];
        const int lr2 = canon_to_runtime[left_dims[2]];

        const int rr0 = canon_to_runtime[right_dims[0]];
        const int rr1 = canon_to_runtime[right_dims[1]];
        const int rr2 = canon_to_runtime[right_dims[2]];

        // This triplet-reuse implementation requires the SVD left side
        // to be exactly the triplet pairs ij,ik,jk.
        //
        // It may be in any local order, but the runtime slots must be
        // drawn from {0,1,3}.
        bool left_ok =
            ((lr0 == 0 || lr0 == 1 || lr0 == 3) &&
             (lr1 == 0 || lr1 == 1 || lr1 == 3) &&
             (lr2 == 0 || lr2 == 1 || lr2 == 3));

        bool right_ok =
            ((rr0 == 2 || rr0 == 4 || rr0 == 5) &&
             (rr1 == 2 || rr1 == 4 || rr1 == 5) &&
             (rr2 == 2 || rr2 == 4 || rr2 == 5));

        if (!left_ok || !right_ok)
            return false;

        double rleft[3];

        for (int q = 0; q < 3; q++)
        {
            int runtime_slot = canon_to_runtime[left_dims[q]];

            if (runtime_slot == 0)
                rleft[q] = dx_trip_013[0];
            else if (runtime_slot == 1)
                rleft[q] = dx_trip_013[1];
            else if (runtime_slot == 3)
                rleft[q] = dx_trip_013[2];
            else
                return false;
        }

        const int R = tab_4b_svd3x3_rank[quadidx];

        reuse.valid = true;
        reuse.use_svd3x3 = true;
        reuse.quadidx = quadidx;
        reuse.type_l_context = typ_idxs[3];
        reuse.rank = R;

        reuse.left_runtime[0] = lr0;
        reuse.left_runtime[1] = lr1;
        reuse.left_runtime[2] = lr2;

        reuse.right_runtime[0] = rr0;
        reuse.right_runtime[1] = rr1;
        reuse.right_runtime[2] = rr2;

        reuse.X.resize(R);
        reuse.X0.resize(R);
        reuse.X1.resize(R);
        reuse.X2.resize(R);

        interpolateSVD3x3SideLinear(tab_4b_svd3x3_left[quadidx], rleft, reuse.X.data(), reuse.X0.data(), reuse.X1.data(), reuse.X2.data());

        return true;
    }
#endif

#ifdef TABULATION
    if (tabulate_4B_svd4x2 || tabulate_4B_cp || tabulate_4B_cp_direct)
        return false;
#endif

    // Direct non-tabulated sparse partial contraction.
    reuse.valid = true;
    reuse.use_svd3x3 = false;
    reuse.quadidx = quadidx;
    reuse.type_l_context = typ_idxs[3];

    std::vector<double> &Tn_ij  = tmp.Tn_ij;
    std::vector<double> &Tn_ik  = tmp.Tn_ik;
    std::vector<double> &Tn_jk  = tmp.Tn_jk;

    std::vector<double> &Tnd_ij = tmp.Tnd_ij;
    std::vector<double> &Tnd_ik = tmp.Tnd_ik;
    std::vector<double> &Tnd_jk = tmp.Tnd_jk;

    const int order = poly_orders[2];

    const int pair_type_ij = atom_int_pair_map[typ_idxs[0]*natmtyps + typ_idxs[1]];
    const int pair_type_ik = atom_int_pair_map[typ_idxs[0]*natmtyps + typ_idxs[2]];
    const int pair_type_jk = atom_int_pair_map[typ_idxs[1]*natmtyps + typ_idxs[2]];

    const double cutoff_ij_outer = chimes_4b_cutoff[quadidx][1][mapped_pair_idx[0]];
    const double cutoff_ik_outer = chimes_4b_cutoff[quadidx][1][mapped_pair_idx[1]];
    const double cutoff_jk_outer = chimes_4b_cutoff[quadidx][1][mapped_pair_idx[3]];

    const double cutoff_ij_inner = chimes_4b_cutoff[quadidx][0][mapped_pair_idx[0]];
    const double cutoff_ik_inner = chimes_4b_cutoff[quadidx][0][mapped_pair_idx[1]];
    const double cutoff_jk_inner = chimes_4b_cutoff[quadidx][0][mapped_pair_idx[3]];

    set_cheby_polys(Tn_ij, Tnd_ij, dx_trip_013[0], morse_var[pair_type_ij], cutoff_ij_inner, cutoff_ij_outer, order);

    set_cheby_polys(Tn_ik, Tnd_ik, dx_trip_013[1], morse_var[pair_type_ik], cutoff_ik_inner, cutoff_ik_outer, order);

    set_cheby_polys(Tn_jk, Tnd_jk, dx_trip_013[2], morse_var[pair_type_jk], cutoff_jk_inner, cutoff_jk_outer, order);

    double fcut_ij, fcutderiv_ij;
    double fcut_ik, fcutderiv_ik;
    double fcut_jk, fcutderiv_jk;

    get_fcut(dx_trip_013[0], cutoff_ij_outer, fcut_ij, fcutderiv_ij);
    get_fcut(dx_trip_013[1], cutoff_ik_outer, fcut_ik, fcutderiv_ik);
    get_fcut(dx_trip_013[2], cutoff_jk_outer, fcut_jk, fcutderiv_jk);

    const int nterms = ncoeffs_4b[quadidx];

    reuse.p_il.reserve(nterms);
    reuse.p_jl.reserve(nterms);
    reuse.p_kl.reserve(nterms);

    reuse.A.reserve(nterms);
    reuse.A_ij.reserve(nterms);
    reuse.A_ik.reserve(nterms);
    reuse.A_jk.reserve(nterms);

    for (int coeffs = 0; coeffs < nterms; coeffs++)
    {
        int powers[6];

        for (int p = 0; p < 6; p++)
            powers[p] = chimes_4b_powers[quadidx][coeffs][mapped_pair_idx[p]];

        const int p_ij = powers[0];
        const int p_ik = powers[1];
        const int p_il = powers[2];
        const int p_jk = powers[3];
        const int p_jl = powers[4];
        const int p_kl = powers[5];

        const double coeff = chimes_4b_params[quadidx][coeffs];

        const double G_ij =
            fcut_ij * Tn_ij[p_ij];

        const double G_ik =
            fcut_ik * Tn_ik[p_ik];

        const double G_jk =
            fcut_jk * Tn_jk[p_jk];

        const double dG_ij =
            fcutderiv_ij * Tn_ij[p_ij] +
            fcut_ij * Tnd_ij[p_ij];

        const double dG_ik =
            fcutderiv_ik * Tn_ik[p_ik] +
            fcut_ik * Tnd_ik[p_ik];

        const double dG_jk =
            fcutderiv_jk * Tn_jk[p_jk] +
            fcut_jk * Tnd_jk[p_jk];

        reuse.p_il.push_back(p_il);
        reuse.p_jl.push_back(p_jl);
        reuse.p_kl.push_back(p_kl);

        reuse.A.push_back(coeff * G_ij * G_ik * G_jk);

        reuse.A_ij.push_back(coeff * dG_ij * G_ik * G_jk);

        reuse.A_ik.push_back(coeff * G_ij * dG_ik * G_jk);

        reuse.A_jk.push_back(coeff * G_ij * G_ik * dG_jk);
    }

    return true;
}

void chimesFF::compute_4B_from_triplet_reuse(const std::vector<double> & dx, const std::vector<double> & dr, const std::vector<int> & typ_idxs, const chimes4BTripletReuseTmp & reuse, std::vector<double> & force, std::vector<double> & stress, double & energy, chimes4BTmp & tmp)
{
    if (!reuse.valid)
        return;

    const int quadidx = reuse.quadidx;

    if (quadidx < 0)
        return;

    const int idx =
        typ_idxs[0]*natmtyps*natmtyps*natmtyps +
        typ_idxs[1]*natmtyps*natmtyps +
        typ_idxs[2]*natmtyps +
        typ_idxs[3];

    std::vector<int> & mapped_pair_idx = pair_int_quad_map[idx];

    // Full 4B cutoff check.
    for (int p = 0; p < 6; p++)
    {
        if (dx[p] >= chimes_4b_cutoff[quadidx][1][mapped_pair_idx[p]])
            return;
    }

    double dE_pair[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

#ifdef TABULATION
    if (reuse.use_cp_direct)
    {
        compute_4B_cp_direct_from_triplet_reuse(dx, dr, typ_idxs, reuse, force, stress, energy, tmp);

        return;
    }

    if (reuse.use_cp_tab)
    {
        compute_4B_cp_tab_from_triplet_reuse(dx, dr, typ_idxs, reuse, force, stress, energy, tmp);

        return;
    }
#endif

#ifdef TABULATION
    if (reuse.use_svd3x3)
    {
        const int R = reuse.rank;

        double rright[3];

        for (int q = 0; q < 3; q++)
            rright[q] = dx[reuse.right_runtime[q]];

        tmp.resize_svd_rank(R);

        double *Y  = tmp.svd_Y.data();
        double *Y0 = tmp.svd_Y0.data();
        double *Y1 = tmp.svd_Y1.data();
        double *Y2 = tmp.svd_Y2.data();

        interpolateSVD3x3SideLinear(tab_4b_svd3x3_right[quadidx], rright, Y, Y0, Y1, Y2);

        double e4 = 0.0;

        double dL0 = 0.0;
        double dL1 = 0.0;
        double dL2 = 0.0;

        double dR0 = 0.0;
        double dR1 = 0.0;
        double dR2 = 0.0;

        for (int p = 0; p < R; p++)
        {
            const double X  = reuse.X[p];
            const double X0 = reuse.X0[p];
            const double X1 = reuse.X1[p];
            const double X2 = reuse.X2[p];

            const double y  = Y[p];
            const double y0 = Y0[p];
            const double y1 = Y1[p];
            const double y2 = Y2[p];

            e4  += X * y;

            dL0 += X0 * y;
            dL1 += X1 * y;
            dL2 += X2 * y;

            dR0 += X * y0;
            dR1 += X * y1;
            dR2 += X * y2;
        }

        energy += e4;

        dE_pair[reuse.left_runtime[0]] = dL0;
        dE_pair[reuse.left_runtime[1]] = dL1;
        dE_pair[reuse.left_runtime[2]] = dL2;

        dE_pair[reuse.right_runtime[0]] = dR0;
        dE_pair[reuse.right_runtime[1]] = dR1;
        dE_pair[reuse.right_runtime[2]] = dR2;

        double fs[6];

        for (int p = 0; p < 6; p++)
            fs[p] = dE_pair[p] / dx[p];

        chimes_accumulate_4b_force_stress_from_scalars(dr, fs, force, stress);

        return;
    }
#endif

    // Direct non-tabulated polynomial finish.
    std::vector<double> &Tn_il  = tmp.Tn_il;
    std::vector<double> &Tn_jl  = tmp.Tn_jl;
    std::vector<double> &Tn_kl  = tmp.Tn_kl;

    std::vector<double> &Tnd_il = tmp.Tnd_il;
    std::vector<double> &Tnd_jl = tmp.Tnd_jl;
    std::vector<double> &Tnd_kl = tmp.Tnd_kl;

    const int order = poly_orders[2];

    const int pair_type_il = atom_int_pair_map[typ_idxs[0]*natmtyps + typ_idxs[3]];
    const int pair_type_jl = atom_int_pair_map[typ_idxs[1]*natmtyps + typ_idxs[3]];
    const int pair_type_kl = atom_int_pair_map[typ_idxs[2]*natmtyps + typ_idxs[3]];

    const double cutoff_il_outer = chimes_4b_cutoff[quadidx][1][mapped_pair_idx[2]];
    const double cutoff_jl_outer = chimes_4b_cutoff[quadidx][1][mapped_pair_idx[4]];
    const double cutoff_kl_outer = chimes_4b_cutoff[quadidx][1][mapped_pair_idx[5]];

    const double cutoff_il_inner = chimes_4b_cutoff[quadidx][0][mapped_pair_idx[2]];
    const double cutoff_jl_inner = chimes_4b_cutoff[quadidx][0][mapped_pair_idx[4]];
    const double cutoff_kl_inner = chimes_4b_cutoff[quadidx][0][mapped_pair_idx[5]];

    set_cheby_polys(Tn_il, Tnd_il, dx[2], morse_var[pair_type_il], cutoff_il_inner, cutoff_il_outer, order);

    set_cheby_polys(Tn_jl, Tnd_jl, dx[4], morse_var[pair_type_jl], cutoff_jl_inner, cutoff_jl_outer, order);

    set_cheby_polys(Tn_kl, Tnd_kl, dx[5], morse_var[pair_type_kl], cutoff_kl_inner, cutoff_kl_outer, order);

    double fcut_il, fcutderiv_il;
    double fcut_jl, fcutderiv_jl;
    double fcut_kl, fcutderiv_kl;

    get_fcut(dx[2], cutoff_il_outer, fcut_il, fcutderiv_il);
    get_fcut(dx[4], cutoff_jl_outer, fcut_jl, fcutderiv_jl);
    get_fcut(dx[5], cutoff_kl_outer, fcut_kl, fcutderiv_kl);

    double dE_ij = 0.0;
    double dE_ik = 0.0;
    double dE_il = 0.0;
    double dE_jk = 0.0;
    double dE_jl = 0.0;
    double dE_kl = 0.0;

    const int nterms = (int)reuse.A.size();

    for (int q = 0; q < nterms; q++)
    {
        const int p_il = reuse.p_il[q];
        const int p_jl = reuse.p_jl[q];
        const int p_kl = reuse.p_kl[q];

        const double G_il =
            fcut_il * Tn_il[p_il];

        const double G_jl =
            fcut_jl * Tn_jl[p_jl];

        const double G_kl =
            fcut_kl * Tn_kl[p_kl];

        const double dG_il =
            fcutderiv_il * Tn_il[p_il] +
            fcut_il * Tnd_il[p_il];

        const double dG_jl =
            fcutderiv_jl * Tn_jl[p_jl] +
            fcut_jl * Tnd_jl[p_jl];

        const double dG_kl =
            fcutderiv_kl * Tn_kl[p_kl] +
            fcut_kl * Tnd_kl[p_kl];

        const double right = G_il * G_jl * G_kl;

        energy += reuse.A[q] * right;

        dE_ij += reuse.A_ij[q] * right;
        dE_ik += reuse.A_ik[q] * right;
        dE_jk += reuse.A_jk[q] * right;

        dE_il += reuse.A[q] * dG_il * G_jl * G_kl;
        dE_jl += reuse.A[q] * G_il * dG_jl * G_kl;
        dE_kl += reuse.A[q] * G_il * G_jl * dG_kl;
    }

    dE_pair[0] = dE_ij;
    dE_pair[1] = dE_ik;
    dE_pair[2] = dE_il;
    dE_pair[3] = dE_jk;
    dE_pair[4] = dE_jl;
    dE_pair[5] = dE_kl;

    double fs[6];

    for (int p = 0; p < 6; p++)
        fs[p] = dE_pair[p] / dx[p];

    chimes_accumulate_4b_force_stress_from_scalars(dr, fs, force, stress);
}
