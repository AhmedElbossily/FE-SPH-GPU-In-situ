// Copyright ETH Zurich, IWF

// This file is part of iwf_mfree_gpu_3d.

// iwf_mfree_gpu_3d is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
//(at your option) any later version.

// iwf_mfree_gpu_3d is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with mfree_iwf.  If not, see <http://www.gnu.org/licenses/>.

#include "solid_state_processes.h"

struct Point
{
	float_x x;
	float_x y;
	float_x z;
};

void generate_circular_arrangement(float_x n, float_x r, float_x z, std::vector<Point> &points)
{

	if (r == 0)
	{
		Point point;
		point.x = r;
		point.y = r;
		point.z = z;
		points.push_back(point);
	}

	for (int i = 0; i < n; i++)
	{
		double angle = 2 * M_PI * i / n;
		Point point;
		point.x = r * cos(angle);
		point.y = r * sin(angle);
		point.z = z;
		points.push_back(point);
	}
}

float_x distance(Point a, Point b)
{

	float deff_x = a.x - b.x;
	float deff_y = a.y - b.y;
	return sqrt(deff_x * deff_x + deff_y * deff_y);
}

void generate_circular_points(float_x diameter, float_x dz, float_x zz, std::vector<Point> &points)
{
	float_x r = 0.0;
	while (r < diameter / 2.0)
	{
		int n = static_cast<int>((2 * M_PI * r) / dz);
		generate_circular_arrangement(n, r, zz, points);
		r += dz;
	}
}

void generate_circular_points_hollow(float_x outer_diameter, float_x inner_diameter, float_x dz, float_x zz, std::vector<Point> &points)
{
	float_x r = 0.0;
	while (r < outer_diameter / 2.0)
	{
		if (r < inner_diameter / 2.0)
		{
			r += dz;
			continue;
		}
		int n = static_cast<int>((2 * M_PI * r) / dz);
		generate_circular_arrangement(n, r, zz, points);
		r += dz;
	}
}

void generate_grid_points(float_x container_outer_d, float_x orifice_d, int nx, int ny, float_x dz, float_x zz, std::vector<Point> &points)
{
	for (int i = 0; i < nx; ++i)
	{
		for (int j = 0; j < ny; ++j)
		{
			float_x x = -nx / 2.0 * dz + i * dz;
			float_x y = -ny / 2.0 * dz + j * dz;
			float_x radius = sqrt(x * x + y * y);
			if (radius > container_outer_d / 2.0 || radius < orifice_d / 2.0)
				continue;
			points.push_back(Point{x, y, zz});
		}
	}
}

void generate_grid_points(float_x container_outer_d, float_x orifice_d, int nx, int ny, float_x dz, float_x zz, std::vector<Point> &points, float_x die_outer_diameter, bool flag)
{
	for (int i = 0; i < nx; ++i)
	{
		for (int j = 0; j < ny; ++j)
		{
			float_x x = -nx / 2.0 * dz + i * dz;
			float_x y = -ny / 2.0 * dz + j * dz;
			float_x radius = sqrt(x * x + y * y);
			
			if (radius > container_outer_d / 2.0 || radius < orifice_d / 2.0 )
				continue;
			points.push_back(Point{x, y, zz});
		}
	}
}


float_x find_lowest_point_z(const std::vector<Point> &points)
{
	if (points.empty())
	{
		throw std::runtime_error("The points vector is empty.");
	}

	printf("find lowest point z\n");

	float_x lowest_point = std::numeric_limits<float_x>::max();
	for (const auto &point : points)
	{
		if (point.z < lowest_point)
		{
			lowest_point = point.z;
		}
	}

	return lowest_point;
}

void find_min_max_xy(const std::vector<Point> &points, float_x &min_x, float_x &max_x, float_x &min_y, float_x &max_y,
					 float_x &min_z, float_x &max_z)
{
	if (points.empty())
	{
		throw std::runtime_error("The points vector is empty.");
	}

	min_x = std::numeric_limits<float_x>::max();
	max_x = std::numeric_limits<float_x>::lowest();
	min_y = std::numeric_limits<float_x>::max();
	max_y = std::numeric_limits<float_x>::lowest();
	min_z = std::numeric_limits<float_x>::max();
	max_z = std::numeric_limits<float_x>::lowest();

	for (const auto &point : points)
	{
		if (point.x < min_x)
			min_x = point.x;
		if (point.x > max_x)
			max_x = point.x;
		if (point.y < min_y)
			min_y = point.y;
		if (point.y > max_y)
			max_y = point.y;
		if (point.z < min_z)
			min_z = point.z;
		if (point.z > max_z)
			max_z = point.z;
	}
}

particle_gpu *setup_RFSSW(int nbox, grid_base **grid)
{
	phys_constants phys = make_phys_constants();
	corr_constants corr = make_corr_constants();
	trml_constants trml_wp = make_trml_constants();
	trml_constants trml_tool = make_trml_constants();
	joco_constants joco = make_joco_constants();

	// Constants
	constexpr float_x ms = 1.e5;
	constexpr float_x dz = 0.4;
	constexpr float_x hdx = 1.3;

	// dimensions of the workpiece
	constexpr float_x die_outer_diameter = 15.0;
	constexpr float_x die_height = 10.0;
	constexpr float_x die_height_inside_container = 5.0;
	constexpr float_x orifice_diameter = 5.0;
	constexpr float_x orifice_length = 2.5;
	constexpr float_x After_orifice_diameter = 7.0;
	constexpr float_x container_thickness = 5.0;
	constexpr float_x billet_height = 45.0;

	global_Vsf = 10.;
	global_orifice_radius = orifice_diameter / 2.0;
	global_die_radius = die_outer_diameter / 2.0;
	global_dz = dz;

	// BC
	global_shoulder_velocity = -0.05 * global_Vsf;
	global_wz = 300. * 0.104719755 * global_Vsf;
	glm::vec3 w(0.0, 0.0, global_wz);

	int nx = static_cast<int>((die_outer_diameter + 2 * container_thickness) / dz) + 1;
	int ny = nx;

	std::vector<Point> points;
	float_x zz = 0;
	bool flag = true;
	while (zz < container_thickness + billet_height + die_height)
	{
		if (zz < container_thickness )
		{
			generate_grid_points(die_outer_diameter + 2 * container_thickness, 0, nx, ny, dz, zz, points);
		}
		else if (zz < container_thickness + billet_height)
		{
			generate_grid_points(die_outer_diameter + 2 * container_thickness, 0, nx, ny, dz, zz, points, die_outer_diameter, flag);
			flag = false;
		}
		else if (zz < container_thickness + billet_height + die_height_inside_container)
		{
			if (zz < container_thickness + billet_height + orifice_length)
				generate_grid_points(die_outer_diameter + 2 * container_thickness, orifice_diameter, nx, ny, dz, zz, points);
			else
				generate_grid_points(die_outer_diameter + 2 * container_thickness, After_orifice_diameter, nx, ny, dz, zz, points);
		}
		else
		{
			generate_grid_points(die_outer_diameter, After_orifice_diameter, nx, ny, dz, zz, points);
		}
		zz += dz;
	}

	// physical constants 
	//https://asm.matweb.com/search/specificmaterial.asp?bassnum=ma2024t4
	phys.E = 70.1e9;
	phys.nu = 0.33;
	phys.rho0 = 2780.0 * 1.0e-6 * ms;
	phys.G = phys.E / (2. * (1. + phys.nu));
	phys.K = 2.0 * phys.G * (1 + phys.nu) / (3 * (1 - 2 * phys.nu));
	phys.mass = dz * dz * dz * phys.rho0;

	// Johnson Cook Constants substrate
	//https://www.sciencedirect.com/science/article/pii/S0013794406000427#bib11
	/*joco.A = 352.e6;
	joco.B = 0.; //440.e6;
	joco.C = 0.0083;
	joco.m = 1.0;
	joco.n = 0.; // 0.42
	joco.Tref = 20.;
	joco.Tmelt = 570.;
	joco.eps_dot_ref = 3.33e-4;
	joco.clamp_temp = 1.;*/

	//https://www.sciencedirect.com/science/article/pii/S0020740317300796
	joco.A = 200.e6;
	joco.B = 0.; //300.e6;
	joco.C = 0.003;
	joco.m = 1.0;
	joco.n = 0.; // 0.675
	joco.Tref = 20.;
	joco.Tmelt = 580.;
	joco.eps_dot_ref = 1.0;
	joco.clamp_temp = 1.;


	// Thermal Constants
	//https://asm.matweb.com/search/specificmaterial.asp?bassnum=ma2024t4
	trml_wp.cp = (875. * 1.0e6) / ms;			   // Heat Capacity
	trml_wp.tq = 0.9;							   // Taylor-Quinney Coefficient
	trml_wp.k = 121. * 1.0e6 * global_Vsf;		   // Thermal Conduction
	trml_wp.alpha = 1. / (phys.rho0 * trml_wp.cp); // Thermal diffusivity
	trml_wp.eta = 0.9;
	trml_wp.T_init = joco.Tref; // Initial Temperature

	// Thermal Constants steel
	float_x steel_rho = 7850.0 * 1.0e-6 * ms;
	trml_tool.cp = (560.0 * 1.0e6) / ms;			   // Heat Capacity
	trml_tool.tq = 0.9;								   // Taylor-Quinney Coefficient
	trml_tool.k = 33.0 * 1.0e6 * global_Vsf;		   // Thermal Conduction
	trml_tool.alpha = 1. / (steel_rho * trml_tool.cp); // Thermal diffusivity
	trml_tool.eta = 0.9;
	trml_tool.T_init = joco.Tref; // Initial Temperature

	// Corrector Constants
	corr.alpha = 1.;
	corr.beta = 1.;
	corr.eta = 0.1;
	corr.xspheps = 0.01;
	corr.stresseps = 0.3;

	/*
	corr.alpha = 0.1;
	corr.beta = 0.1;
	corr.eta = 0.1;
	corr.xspheps = 0.01;
	corr.stresseps = 0.0;*/

	float_x h1 = 1. / (hdx * dz);
	float_x q = dz * h1;
	float_x fac = (M_1_PI)*h1 * h1 * h1;
	corr.wdeltap = fac * (1 - 1.5 * q * q * (1 - 0.5 * q));

	int n = points.size();
	float_x lowest_point_z = find_lowest_point_z(points);
	float_x min_x, max_x, min_y, max_y, min_z, max_z;
	find_min_max_xy(points, min_x, max_x, min_y, max_y, min_z, max_z);
	printf("lowest point z: %f\n", lowest_point_z);
	printf("min_x: %f, max_x: %f, min_y: %f, max_y: %f\n", min_x, max_x, min_y, max_y);

	float_x margin = 1.5 * dz;
	float3_t lc = make_float3_t(min_x - margin, min_y - margin, min_z - margin);
	float3_t uc = make_float3_t(max_x + margin, max_y + margin, max_z + margin);
	printf("bounding box:\n");
	printf("  lower corner: (%f, %f, %f)\n", lc.x, lc.y, lc.z);
	printf("  upper corner: (%f, %f, %f)\n", uc.x, uc.y, uc.z);

	vec3_t lc_vector(lc.x, lc.y, lc.z);
	vec3_t uc_vector(uc.x, uc.y, uc.z);

	*grid = new grid_gpu_green(n, lc, uc, hdx * dz);
	global_blanking = new blanking(lc_vector, uc_vector, vec3_t(0, 0., 0.), global_wz * global_die_radius * global_wz * global_die_radius * 2.);

	printf("calculating with %d\n", n);

	float4_t *pos = new float4_t[n];
	float4_t *vel = new float4_t[n];
	float_x *h = new float_x[n];
	float_x *rho = new float_x[n];
	float_x *T = new float_x[n];
	float_x *tool_p = new float_x[n];
	float_x *fixed = new float_x[n];

	for (int i = 0; i < n; i++)
	{
		float_x radius = sqrt(points[i].x * points[i].x + points[i].y * points[i].y);
		pos[i] = {points[i].x, points[i].y, points[i].z, i};
		rho[i] = phys.rho0;
		h[i] = hdx * dz;
		vel[i].x = 0;
		vel[i].y = 0.;
		vel[i].z = 0.;
		vel[i].w = 0.;
		T[i] = joco.Tref;
		tool_p[i] = 0.0;
		fixed[i] = 0.0;

		// die
		if (pos[i].z > billet_height + container_thickness && radius <= die_outer_diameter / 2.0)
		{
			tool_p[i] = 1.0;
			fixed[i] = 1;
			rho[i] = steel_rho;

			glm::vec3 r(pos[i].x, pos[i].y, 0.0);
			glm::vec3 v = glm::cross(w, r);
			vel[i] = {v.x, v.y, global_shoulder_velocity};
			T[i] = joco.Tref;
		}

		// container
		if (pos[i].z <= container_thickness || radius > die_outer_diameter / 2.0)
		{
			tool_p[i] = 1.0;
			fixed[i] = 2;
			rho[i] = steel_rho;
			T[i] = joco.Tref;
		}
	}

	for (int i = 0; i < n; i++)
	{
		if (tool_p[i] == 0.0)
		{
			global_shoulder_contact_surface = std::max(global_shoulder_contact_surface, pos[i].z);
			global_top_surface = global_shoulder_contact_surface;
			global_probe_contact_surface = global_shoulder_contact_surface;
		}

		if (fixed[i] == 2)
		{
			float_x radius = sqrt(points[i].x * points[i].x + points[i].y * points[i].y);
			if ((radius > (die_outer_diameter + 2 * container_thickness - 1.9 * dz) / 2.0) || pos[i].z > container_thickness + billet_height + die_height_inside_container - dz)
				fixed[i] = 3;
		}
		if (pos[i].z == max_z || pos[i].z == min_z)
			fixed[i] = 4;

		if (fixed[i] == 0 && pos[i].z < container_thickness + 3.1 * dz)
			fixed[i] = 5;
	}

	actions_setup_corrector_constants(corr);
	actions_setup_physical_constants(phys);
	actions_setup_thermal_constants_wp(trml_wp);
	actions_setup_thermal_constants_tool(trml_tool);
	actions_setup_johnson_cook_constants(joco);

	interactions_setup_corrector_constants(corr);
	interactions_setup_physical_constants(phys);
	interactions_setup_geometry_constants(*grid);
	interactions_setup_thermal_constants_workpiece(trml_wp);
	interactions_setup_thermal_constants_tool(trml_tool);

	particle_gpu *particles = new particle_gpu(pos, vel, rho, T, h, fixed, tool_p, n);

	float_x max_vel = w.z * (die_outer_diameter / 2.0);
	float_x c0 = sqrt(phys.K / phys.rho0);
	constexpr float_x CFL = 0.3;
	float_x delta_t_max = CFL * hdx * dz / (sqrt(max_vel) + c0);
	global_time_dt = 0.5 * delta_t_max;
	global_time_final = 400.0/global_Vsf;
	printf("time step set to %e\n", global_time_dt);


	global_time_dt_cooling = 1.e-5;
	global_time_cooling = 1.33;

	assert(check_cuda_error());
	return particles;
}
