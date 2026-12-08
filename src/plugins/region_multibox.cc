#include <vector>
/*
 
 region_multibox.cc - A plugin for MUSIC -
 a code to generate multi-scale initial conditions 
 for cosmological simulations 
 
 Copyright (C) 2015 Ben Keller
 
 */

#include <iostream>
#include <cmath>
#include <cassert>
#include <fstream>
#include <sstream>
#include <cctype>
#include <algorithm>

#include "region_generator.hh"
#include "point_file_reader.hh"


typedef std::vector<unsigned> col;
typedef std::vector<col> slice;
typedef std::vector<slice> grid;

typedef struct {
    unsigned x;
    unsigned y;
    unsigned z;
} coord;

typedef std::vector<coord> region;

class region_multibox_plugin : public region_generator_plugin{
private:
    vec3_t cen;
    unsigned res;
    double vfac_;
    grid refgrid;
    
    region where(unsigned level) const
    {
        slice curslice;
        col curcol;
        region equal_region;
        coord cp;
        for(unsigned i=0;i<refgrid.size();i++)
        {
            cp.x = i;
            curslice = refgrid[i];
            for(unsigned j=0;j<curslice.size();j++)
            {
                cp.y = j;
                curcol = curslice[j];
                for(unsigned k=0;k<curcol.size();k++)
                {
                    cp.z = k;
                    if(curcol[k] == level)
                    {
                        equal_region.push_back(cp);
                    }
                }
            }
        }
        return equal_region;
    }
    //periodic wrap of a coordinate into [0,1) and conversion to a cell index in [0,res)
    static unsigned cell_index(double x, unsigned res)
    {
        x -= std::floor(x);
        unsigned i = (unsigned)(x*res);
        return (i >= res) ? res-1 : i;
    }

    //periodic neighbour of cell index i with offset d
    static unsigned wrap_cell(unsigned i, int d, unsigned res)
    {
        return (unsigned)(((int)i + d + (int)res) % (int)res);
    }

    //This function takes the grid, a vector of doubles containing the particle
    //coordinates, and sets each particle-containing gridcell to levelmax_.
    void deposit_particles(std::vector<double> pp, unsigned res)
    {
        unsigned i,j,k;
        std::vector<double>::iterator cp = pp.begin();
        while(cp != pp.end())
        {
            i = cell_index(*(cp), res);
            cp++;
            j = cell_index(*(cp), res);
            cp++;
            k = cell_index(*(cp), res);
            cp++;
            refgrid[i][j][k] = levelmax_;
        }
    }

    //This function takes the grid, which has been already had particles
    //deposited onto it, and set to the maximum refinement level.  It then
    //fills the remaining refinement levels
    void build_refgrid()
    {
        region curregion;
        //Build an extra layer about the maxlevel layer.
        curregion = where(levelmax_);
        for(region::iterator cp= curregion.begin(); cp != curregion.end(); ++cp)
        {
            for(int i=-1; i<2; i++)
            {
                for(int j=-1; j<2; j++)
                {
                    for(int k=-1; k<2; k++)
                    {
                        if(refgrid[wrap_cell(cp->x,i,res)][wrap_cell(cp->y,j,res)][wrap_cell(cp->z,k,res)] == levelmin_)
                        {
                            refgrid[wrap_cell(cp->x,i,res)][wrap_cell(cp->y,j,res)][wrap_cell(cp->z,k,res)] = levelmax_;
                        }
                    }
                }
            }
        }
        for(unsigned curlevel=levelmax_; curlevel>(levelmin_+1); curlevel--)
        {
            curregion = where(curlevel);
            for(region::iterator cp= curregion.begin(); cp != curregion.end(); ++cp)
            {
                for(int i=-1; i<2; i++)
                {
                    for(int j=-1; j<2; j++)
                    {
                        for(int k=-1; k<2; k++)
                        {
                            if(refgrid[wrap_cell(cp->x,i,res)][wrap_cell(cp->y,j,res)][wrap_cell(cp->z,k,res)] == levelmin_)
                            {
                                refgrid[wrap_cell(cp->x,i,res)][wrap_cell(cp->y,j,res)][wrap_cell(cp->z,k,res)] = curlevel-1;
                            }
                        }
                    }
                }
            }
        }
    }
    
public:
    explicit region_multibox_plugin( config_file& cf )
    : region_generator_plugin( cf )
    {
        res = 1<<(levelmin_-1);
        //check parameters
        if ( !cf.contains_key("setup", "region_point_file"))
        {
            music::elog.Print("Missing parameter \'region_point_file\' needed for region=multibox");
            throw std::runtime_error("Missing parameter for region=multibox");
        }
        if ( cf.contains_key("setup", "region_point_level"))
        {
        res = 1<<(levelmin_-1);
        res = 1<<(cf.get_value<int>("setup","region_point_level")-1);
        }
        vfac_ = cf.get_value<double>("cosmology","vfact");
        if (levelmin_ >= levelmax_)
        {
            music::elog.Print("Why are you specifying a region if you aren't refining?");
            throw std::runtime_error("region=multibox needs levelmax>levelmin");
        }
        std::vector<double> pp;
        point_reader pfr;
        pfr.read_points_from_file(cf.get_value<std::string>("setup", "region_point_file"), vfac_, pp);
        music::ilog.Print("Multibox Resolution: %d", res);
        //Initialize the grid with zeros, the base level
        refgrid = grid(res,slice(res,col(res,levelmin_)));
        //Build the highest refinement region
        deposit_particles(pp, res);
        music::ilog.Print("Deposited Multigrid Particles");
        //Build the intermediate refinement regions
        build_refgrid();
        music::ilog.Print("Built Multigrid");
        get_center(cen);
        if( cf.get_value_safe<bool>("setup", "region_dump_grid", false) )
            dump_grid();
    }
    
    
    void get_AABB( vec3_t& left, vec3_t &right, unsigned level ) const
    {
        left[0] = left[1] = left[2] = 1.0;
        right[0] = right[1] = right[2] = 0.0;
        if( level <= levelmin_ )
        {
            left[0] = left[1] = left[2] = 0.0;
            right[0] = right[1] = right[2] = 1.0;
            return;
        }
        region myres = where(level);
        if (myres.empty())
            return;
        //the region may wrap around the periodic box: measure the extent of the cells
        //relative to the first cell, using the minimum image
        const int ires = (int)res;
        const coord c0 = myres[0];
        const int anchor[3] = { (int)c0.x, (int)c0.y, (int)c0.z };
        int lo[3] = {0,0,0}, hi[3] = {0,0,0};
        for (std::vector<coord>::const_iterator cp = myres.begin(); cp != myres.end(); ++cp)
        {
            const int c[3] = { (int)cp->x, (int)cp->y, (int)cp->z };
            for (int d=0; d<3; ++d)
            {
                int off = c[d] - anchor[d];
                if (off >= ires/2) off -= ires;
                else if (off < -ires/2) off += ires;
                lo[d] = std::min(lo[d], off);
                hi[d] = std::max(hi[d], off);
            }
        }
        for (int d=0; d<3; ++d)
        {
            double l = double(anchor[d] + lo[d]) / res;
            double r = double(anchor[d] + hi[d] + 1) / res; //upper edge of the last cell
            if (l < 0.0) { l += 1.0; r += 1.0; }
            left[d] = l;
            right[d] = r;
        }
    }
    void dump_grid()
    {
        FILE * gridfile = fopen("griddump.dat", "w");
        if (gridfile == NULL)
        {
            music::wlog.Print("region=multibox: cannot open griddump.dat for writing, skipping grid dump");
            return;
        }
        for(unsigned i=0;i<res;i++)
        {
            for(unsigned j=0; j<res; j++)
            {
                for(unsigned k=0;k<res;k++)
                {
                    fprintf(gridfile, "%03d %03d %03d %1d\n", int(i)-int(res*cen[0]),int(j)-int(res*cen[1]),int(k)-int(res*cen[2]), refgrid[i][j][k]);
                }
            }
        }
        fclose(gridfile);
    }
  
    void update_AABB( vec3_t& left, vec3_t& right )
    {
        //no need for this I think?
    }
  
    bool query_point( const vec3_t& x, int level ) const
    {
        //periodic box: wrap the query point into [0,1)
        return (level <= int(refgrid[cell_index(x[0],res)][cell_index(x[1],res)][cell_index(x[2],res)]));
    }
    
    bool is_grid_dim_forced( index3_t& ndims ) const
    {   
        return false; //is this true?
    }
    
    void get_center( vec3_t& xc ) const
    {
        vec3_t xc2;
        get_AABB(xc, xc2, levelmax_);
        for(int i=0; i<3; ++i)
        {
            xc[i] += xc2[i];
            xc[i] *= 0.5;
            xc[i] -= std::floor(xc[i]);
        }
    }

  void get_center_unshifted( vec3_t& xc ) const
  {
      get_center(xc);
  }

};

namespace{
    region_generator_plugin_creator_concrete< region_multibox_plugin > creator("multibox");
}
