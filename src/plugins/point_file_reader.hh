#ifndef POINT_FILE_READER_HH
#define POINT_FILE_READER_HH

#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <logger.hh>

struct point_reader{
    
    int num_columns;
    
    point_reader( void )
    : num_columns( 0 )
    { }
    
    bool isFloat( std::string myString )
    {
        std::istringstream iss(myString);
        double f;
        //iss >> std::noskipws >> f; // noskipws considers leading whitespace invalid
        // Check the entire string was consumed and if either failbit or badbit is set
        iss >> f;
        return iss.eof() && !iss.fail();
    }
    
    template< typename real_t >
    void read_points_from_file( std::string fname, float vfac_, std::vector<real_t>& p )
    {
        std::ifstream ifs(fname.c_str());
        if( !ifs )
        {
            music::elog.Print("region_ellipsoid_plugin::read_points_from_file : Could not open file \'%s\'",fname.c_str());
            throw std::runtime_error("region_ellipsoid_plugin::read_points_from_file : cannot open point file.");
        }
        
        int colcount = 0, row = 0;
        p.clear();
        
        // Lines may be separated by LF or CRLF, columns by any whitespace (spaces, tabs).
        // Empty lines, comment lines ('#') and header lines without any number are skipped.
        std::string line;
        while( getline(ifs,line) )
        {
            ++row;
            
            std::stringstream ss(line);
            std::string tok;
            std::vector<double> vals;
            int nnonnum = 0;
            
            while( ss >> tok )
            {
                if( tok[0] == '#' ) break; // rest of the line is a comment
                char *endp = NULL;
                double v = strtod( tok.c_str(), &endp );
                if( endp == tok.c_str() || *endp != '\0' )
                    ++nnonnum;
                else
                    vals.push_back( v );
            }
            
            if( vals.empty() && (nnonnum == 0 || colcount == 0) )
                continue; // blank, comment or header line
            
            if( nnonnum > 0 )
            {
                music::elog.Print("Region point file \'%s\': non-numeric entry on line %d",fname.c_str(),row);
                throw std::runtime_error("point_reader::read_points_from_file : non-numeric entry in point file.");
            }
            
            if( colcount == 0 )
                colcount = (int)vals.size();
            else if( (int)vals.size() != colcount )
            {
                music::elog.Print("Region point file \'%s\': line %d has %d columns, expected %d",fname.c_str(),row,(int)vals.size(),colcount);
                throw std::runtime_error("point_reader::read_points_from_file : inconsistent number of columns in point file.");
            }
            
            p.insert( p.end(), vals.begin(), vals.end() );
        }
        
        if( p.empty() )
        {
            music::elog.Print("Region point file \'%s\' does not contain any points",fname.c_str());
            throw std::runtime_error("point_reader::read_points_from_file : point file is empty.");
        }
        
        music::ilog.Print("region point file appears to contain %d columns",colcount);
        
        if( colcount != 3 && colcount != 6 )
        {
            music::elog.Print("Region point file \'%s\' has %d columns, but only 3 (positions) or 6 (positions and velocities) are supported",fname.c_str(),colcount);
            throw std::runtime_error("point_reader::read_points_from_file : unsupported number of columns in point file.");
        }
        
        double x0[3] = { p[0],p[1],p[2] }, dx;
        
        if( colcount == 3 )
        {
            // only positions are given
            
            for( size_t i=3; i<p.size(); i+=3 )
            {
                for( size_t j=0; j<3; ++j )
                {
                    dx = p[i+j]-x0[j];
                    if( dx < -0.5 ) dx += 1.0;
                    else if( dx > 0.5 ) dx -= 1.0;
                    p[i+j] = x0[j] + dx;
                }
            }
        }
        else if( colcount == 6 )
        {
            // positions and velocities are given
            
            //... include the velocties to unapply Zeldovich approx.
            
            for( size_t j=3; j<6; ++j )
            {
                dx = (p[j-3]-p[j]/vfac_)-x0[j-3];
                if( dx < -0.5 ) dx += 1.0;
                else if( dx > 0.5 ) dx -= 1.0;
                p[j] = x0[j-3] + dx;
            }
            
            for( size_t i=6; i<p.size(); i+=6 )
            {
                for( size_t j=0; j<3; ++j )
                {
                    dx = p[i+j]-x0[j];
                    if( dx < -0.5 ) dx += 1.0;
                    else if( dx > 0.5 ) dx -= 1.0;
                    p[i+j] = x0[j] + dx;
                }
                
                for( size_t j=3; j<6; ++j )
                {
                    dx = (p[i+j-3]-p[i+j]/vfac_)-x0[j-3];
                    if( dx < -0.5 ) dx += 1.0;
                    else if( dx > 0.5 ) dx -= 1.0;
                    p[i+j] = x0[j-3] + dx;
                }
            }
        }
        
        num_columns = colcount;
    }
    
    
};


#endif