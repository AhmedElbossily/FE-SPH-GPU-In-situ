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

#include "vtk_writer.h"

#include <limits>

// Add material-specific activation energy and gas constant
static const double ACTIVATION_ENERGY_J_PER_MOL = 142000.0;
static const double GAS_CONSTANT_J_PER_MOL_K = 8.314462618;

bool m_individual_tool_files = false;

void generate_gnuplot_script(const char *filename, const char *output, const char *title, const char *datafile)
{
	FILE *gnuplot_script = fopen(filename, "w");
	fprintf(gnuplot_script, "set terminal png size 800,600\n");
	fprintf(gnuplot_script, "set output '%s'\n", output);
	fprintf(gnuplot_script, "set title '%s'\n", title);
	fprintf(gnuplot_script, "set xlabel 'Time [s]'\n");
	fprintf(gnuplot_script, "set ylabel 'Temperature [°C]'\n");
	fprintf(gnuplot_script, "set grid\n");
	fprintf(gnuplot_script, "plot '%s' using 1:2 with linespoints title 'Temperature'\n", datafile);
	fclose(gnuplot_script);

	// Execute GNUplot script
	char command[256];
	sprintf(command, "/usr/bin/gnuplot %s", filename);
	system(command);
}

// Variant of gnuplot script generator that allows custom Y label
void generate_gnuplot_script_with_ylabel(const char *filename, const char *output, const char *title, const char *datafile, const char *ylabel)
{
	FILE *gnuplot_script = fopen(filename, "w");
	fprintf(gnuplot_script, "set terminal png size 800,600\n");
	fprintf(gnuplot_script, "set output '%s'\n", output);
	fprintf(gnuplot_script, "set title '%s'\n", title);
	fprintf(gnuplot_script, "set xlabel 'Time [s]'\n");
	fprintf(gnuplot_script, "set ylabel '%s'\n", ylabel);
	fprintf(gnuplot_script, "set grid\n");
	fprintf(gnuplot_script, "plot '%s' using 1:2 with linespoints title '%s'\n", datafile, title);
	fclose(gnuplot_script);

	char command[256];
	sprintf(command, "/usr/bin/gnuplot %s", filename);
	system(command);
}

void generate_gnuplot_script_multi_temperature(const char *filename, const char *output, const char *title, const char *datafile)
{
	FILE *gnuplot_script = fopen(filename, "w");
	fprintf(gnuplot_script, "set terminal png size 1000,600\n");
	fprintf(gnuplot_script, "set output '%s'\n", output);
	fprintf(gnuplot_script, "set title '%s'\n", title);
	fprintf(gnuplot_script, "set xlabel 'Time [s]'\n");
	fprintf(gnuplot_script, "set ylabel 'Temperature [°C]'\n");
	fprintf(gnuplot_script, "set grid\n");
	fprintf(gnuplot_script, "plot '%s' using 1:2 with linespoints title 'Die Temperature', ", datafile);
	fprintf(gnuplot_script, "'%s' using 1:3 with linespoints title 'TC1 (8mm)', ", datafile);
	fprintf(gnuplot_script, "'%s' using 1:4 with linespoints title 'TC2 (13mm)', ", datafile);
	fprintf(gnuplot_script, "'%s' using 1:5 with linespoints title 'TC3 (18mm)', ", datafile);
	fprintf(gnuplot_script, "'%s' using 1:6 with linespoints title 'TC4 (23mm)', ", datafile);
	fprintf(gnuplot_script, "'%s' using 1:7 with linespoints title 'TC5 (52mm)'\n", datafile);
	fclose(gnuplot_script);

	char command[256];
	sprintf(command, "/usr/bin/gnuplot %s", filename);
	system(command);
}

void report_die_displacement()
{
	// Benchmarks that do not initialize a die contact surface do not
	// produce a displacement history.
	if (global_shoulder_contact_surface == std::numeric_limits<float_x>::min())
		return;

	FILE *die_displacement = fopen("Results_summary/die_displacement.csv", "a+");
	if (die_displacement == nullptr)
		return;

	const float_x physical_time = global_time_current * global_Vsf;
	const float_x displacement_z = -global_shoulder_contact_surface + global_top_surface;
	fprintf(die_displacement, "%.2f, %.9f\n", physical_time, displacement_z);
	fflush(die_displacement);
	fclose(die_displacement);

	generate_gnuplot_script_with_ylabel(
		"Results_summary/plot_die_displacement.gp",
		"Results_summary/ct_vs_die_displacement.png",
		"Time vs Die Z-Displacement",
		"Results_summary/die_displacement.csv",
		"Signed Z-Displacement [mm]");
}

void report_temp(float_x *h_temp, float4_t *h_pos, float_x *h_blanked, float_x *fixed, int _num_part, float4_t *h_vel_bc)
{
	FILE *m_temp = fopen("Results_summary/temp.csv", "a+");
	FILE *energy = fopen("Results_summary/energy.csv", "a+");

	float_x temp_die = 0.;
	float_x temp_tc1 = 0.;
	float_x temp_tc2 = 0.;
	float_x temp_tc3 = 0.;
	float_x temp_tc4 = 0.;
	float_x temp_tc5 = 0.;

	int count_die = 0;
	int count_tc1 = 0;
	int count_tc2 = 0;
	int count_tc3 = 0;
	int count_tc4 = 0;
	int count_tc5 = 0;

	constexpr float_x R_die = 5.25;
	constexpr float_x R_container = 8.;

	float_x accumulated_temp_plastic_work = 0.0;
	float_x accumulated_temp_fric_work = 0.0;

	float_x z = std::numeric_limits<float_x>::max();
	float_x z_max_fixed_2 = std::numeric_limits<float_x>::lowest();
	for (int i = 0; i < _num_part; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		if (fixed[i] == 1. && h_pos[i].z < z)
			z = h_pos[i].z;

		if (fixed[i] == 2. && h_pos[i].z > z_max_fixed_2)
			z_max_fixed_2 = h_pos[i].z;
	}

	// Measuring levels tc1, tc2, tc3, tc4, tc5 are 8, 13, 18, 23, 52 mm below z_max_fixed_2
	float_x z_tc1 = z_max_fixed_2 - 8.0;
	float_x z_tc2 = z_max_fixed_2 - 13.0;
	float_x z_tc3 = z_max_fixed_2 - 18.0;
	float_x z_tc4 = z_max_fixed_2 - 23.0;
	float_x z_tc5 = z_max_fixed_2 - 52.0;
	for (int i = 0; i < _num_part; i++)
	{
		if (h_blanked[i] == 1.)
			continue;

		if (fixed[i] == 0. || fixed[i] == 5.)
		{
			accumulated_temp_plastic_work += h_vel_bc[i].x; // Using vel_bc.x to store plastic work converted to heat
			accumulated_temp_fric_work += h_vel_bc[i].y;	// Using vel_bc.y to store friction work converted to heat
		}

		float_x r = sqrt(h_pos[i].x * h_pos[i].x + h_pos[i].y * h_pos[i].y);

		if (fixed[i] == 1.)
		{
			
			if (r > R_die - 0.5 && r < R_die + 0.5 && h_pos[i].z == z)
			{
				temp_die += h_temp[i];
				count_die++;
			}
		}

		if (fixed[i] == 2.)
		{

			if (r > R_container - 0.5 && r < R_container + 0.5 && h_pos[i].z > z_tc1 - 0.5 && h_pos[i].z < z_tc1 + 0.5)
			{
				temp_tc1 += h_temp[i];
				count_tc1++;
			}

			if (r > R_container - 0.5 && r < R_container + 0.5 && h_pos[i].z > z_tc2 - 0.5 && h_pos[i].z < z_tc2 + 0.5)
			{
				temp_tc2 += h_temp[i];
				count_tc2++;
			}

			if (r > R_container - 0.5 && r < R_container + 0.5 && h_pos[i].z > z_tc3 - 0.5 && h_pos[i].z < z_tc3 + 0.5)
			{
				temp_tc3 += h_temp[i];
				count_tc3++;
			}

			if (r > R_container - 0.5 && r < R_container + 0.5 && h_pos[i].z > z_tc4 - 0.5 && h_pos[i].z < z_tc4 + 0.5)
			{
				temp_tc4 += h_temp[i];
				count_tc4++;
			}

			if (r > 0 && r < 1. && h_pos[i].z > z_tc5 - 0.5 && h_pos[i].z < z_tc5 + 0.5)
			{
				temp_tc5 += h_temp[i];
				count_tc5++;
			}
		}
	}
	float_x avg_temp_die = (count_die > 0) ? temp_die / count_die : 0.;
	float_x avg_temp_tc1 = (count_tc1 > 0) ? temp_tc1 / count_tc1 : 0.;
	float_x avg_temp_tc2 = (count_tc2 > 0) ? temp_tc2 / count_tc2 : 0.;
	float_x avg_temp_tc3 = (count_tc3 > 0) ? temp_tc3 / count_tc3 : 0.;
	float_x avg_temp_tc4 = (count_tc4 > 0) ? temp_tc4 / count_tc4 : 0.;
	float_x avg_temp_tc5 = (count_tc5 > 0) ? temp_tc5 / count_tc5 : 0.;

	float_x ct = global_time_current * global_Vsf;
	fprintf(m_temp, "%.2f, %.2f, %.2f, %.2f, %.2f, %.2f, %.2f\n", ct, avg_temp_die, avg_temp_tc1, avg_temp_tc2, avg_temp_tc3, avg_temp_tc4, avg_temp_tc5);

	float_x frictional_heat_percentage = ((accumulated_temp_plastic_work + accumulated_temp_fric_work) > 0) ? (100.0 * accumulated_temp_fric_work) / (accumulated_temp_plastic_work + accumulated_temp_fric_work) : 0.0;
	fprintf(energy, "%.2f, %.5f, %.5f, %.5f\n", ct, frictional_heat_percentage, accumulated_temp_plastic_work, accumulated_temp_fric_work);
	
	fflush(m_temp);
	fflush(energy);

	fclose(m_temp);
	fclose(energy);

	// Generate GNUplot scripts and plots
	generate_gnuplot_script_with_ylabel("Results_summary/plot_energy.gp", "Results_summary/ct_vs_energy.png", "Time vs frictional heat (%)", "Results_summary/energy.csv", "Frictional heat (%)");
	generate_gnuplot_script_multi_temperature("Results_summary/plot_temperature.gp", "Results_summary/ct_vs_temperature.png", "Time vs Temperature", "Results_summary/temp.csv");
}

void vtk_writer_write_blanking()
{
	char buf[256];
	sprintf(buf, "results/vtk_bbox_%09d.vtk", global_time_step);
	FILE *fp = fopen(buf, "w+");

	vec3_t bbmin, bbmax;
	global_blanking->get_bb(bbmin, bbmax);

	const int num_face = 6;
	const int num_corner = 8;

	// generate 8 corners of tool bbox
	vec3_t c000(bbmin.x, bbmin.y, bbmin.z);
	vec3_t c100(bbmax.x, bbmin.y, bbmin.z);
	vec3_t c110(bbmax.x, bbmax.y, bbmin.z);
	vec3_t c010(bbmin.x, bbmax.y, bbmin.z);

	vec3_t c001(bbmin.x, bbmin.y, bbmax.z);
	vec3_t c101(bbmax.x, bbmin.y, bbmax.z);
	vec3_t c111(bbmax.x, bbmax.y, bbmax.z);
	vec3_t c011(bbmin.x, bbmax.y, bbmax.z);

	std::vector<vec3_t> corners({c000, c100, c110, c010, c001, c101, c111, c011});

	fprintf(fp, "# vtk DataFile Version 2.0\n");
	fprintf(fp, "mfree iwf\n");
	fprintf(fp, "ASCII\n");
	fprintf(fp, "\n");

	fprintf(fp, "DATASET UNSTRUCTURED_GRID\n"); // Particle positions
	fprintf(fp, "POINTS %d float\n", num_corner);

	for (auto &it : corners)
	{
		fprintf(fp, "%f %f %f\n", it.x, it.y, it.z);
	}
	fprintf(fp, "\n");

	fprintf(fp, "CELL_TYPES %d\n", num_face);
	for (int i = 0; i < num_face; i++)
	{
		fprintf(fp, "%d\n", 9);
	}
	fprintf(fp, "\n");

	fprintf(fp, "CELLS %d %d\n", num_face, 5 * num_face);
	fprintf(fp, "4 %d %d %d %d\n", 0, 1, 2, 3);
	fprintf(fp, "4 %d %d %d %d\n", 0, 1, 5, 4);
	fprintf(fp, "4 %d %d %d %d\n", 1, 2, 6, 5);
	fprintf(fp, "4 %d %d %d %d\n", 0, 3, 7, 4);
	fprintf(fp, "4 %d %d %d %d\n", 3, 2, 6, 7);
	fprintf(fp, "4 %d %d %d %d\n", 4, 5, 6, 7);

	fprintf(fp, "\n");

	fclose(fp);
}

void vtk_writer_write(particle_gpu *particles)
{
	static int *h_idx = 0;
	static float4_t *h_pos = 0;
	static float4_t *h_vel = 0;
	static float4_t *h_vel_bc = 0;
	static float3_t *h_vel_t = 0;
	static float_x *h_rho = 0;
	static float_x *h_h = 0;
	static float_x *h_p = 0;
	static float_x *h_T = 0;
	static float_x *h_eps = 0;
	static float_x *h_eps_dot = 0;

	static mat3x3_t *h_S = 0;
	static mat3x3_t *h_S_t = 0;
	static mat3x3_t *h_S_der = 0;
	static mat3x3_t *h_v_der = 0;

	static float_x *h_fixed = 0;
	static float_x *h_blanked = 0;
	static float_x *h_tool_p = 0;
	static float3_t *h_fc = 0;
	static float3_t *h_ft = 0;

	if (h_idx == 0)
	{
		int n_init = particles->N_init;

		// Memory allocation only upon first call;
		h_idx = new int[n_init];
		h_pos = new float4_t[n_init];
		h_vel = new float4_t[n_init];
		h_vel_bc = new float4_t[n_init];
		h_vel_t = new float3_t[n_init];
		h_vel_t = new float3_t[n_init];
		h_rho = new float_x[n_init];
		h_h = new float_x[n_init];
		h_p = new float_x[n_init];
		h_T = new float_x[n_init];
		h_eps = new float_x[n_init];
		h_eps_dot = new float_x[n_init];

		h_S = new mat3x3_t[n_init];
		h_S_t = new mat3x3_t[n_init];
		h_S_der = new mat3x3_t[n_init];
		h_v_der = new mat3x3_t[n_init];

		h_fixed = new float_x[n_init];
		h_blanked = new float_x[n_init];
		h_tool_p = new float_x[n_init];
		h_fc = new float3_t[n_init];
		h_ft = new float3_t[n_init];
	}

	int n = particles->N;

	cudaMemcpy(h_idx, particles->idx, sizeof(int) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_pos, particles->pos, sizeof(float4_t) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_vel, particles->vel, sizeof(float4_t) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_vel_bc, particles->vel_bc, sizeof(float4_t) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_vel_t, particles->vel_t, sizeof(float3_t) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_rho, particles->rho, sizeof(float_x) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_h, particles->h, sizeof(float_x) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_p, particles->p, sizeof(float_x) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_T, particles->T, sizeof(float_x) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_eps, particles->eps_pl, sizeof(float_x) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_eps_dot, particles->eps_pl_dot, sizeof(float_x) * n, cudaMemcpyDeviceToHost);

	cudaMemcpy(h_S_der, particles->S_der, sizeof(mat3x3_t) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_S_t, particles->S_t, sizeof(mat3x3_t) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_S, particles->S, sizeof(mat3x3_t) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_v_der, particles->v_der, sizeof(mat3x3_t) * n, cudaMemcpyDeviceToHost);

	cudaMemcpy(h_fixed, particles->fixed, sizeof(float_x) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_blanked, particles->blanked, sizeof(float_x) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_tool_p, particles->tool_particle, sizeof(float_x) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_fc, particles->fc, sizeof(float3_t) * n, cudaMemcpyDeviceToHost);
	cudaMemcpy(h_ft, particles->ft, sizeof(float3_t) * n, cudaMemcpyDeviceToHost);

	int num_unblanked_part = 0;
	for (int i = 0; i < n; i++)
	{
		if (h_blanked[i] != 1.)
		{
			num_unblanked_part++;
		}
	}

	char buf[256];
	sprintf(buf, "results/vtk_out_%09d.vtk", global_time_step);
	FILE *fp = fopen(buf, "w+");

	fprintf(fp, "# vtk DataFile Version 2.0\n");
	fprintf(fp, "mfree iwf\n");
	fprintf(fp, "ASCII\n");
	fprintf(fp, "\n");

	fprintf(fp, "DATASET UNSTRUCTURED_GRID\n"); // Particle positions
	fprintf(fp, "POINTS %d float\n", num_unblanked_part);
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f %f %f\n", h_pos[i].x, h_pos[i].y, h_pos[i].z);
	}
	fprintf(fp, "\n");

	fprintf(fp, "CELLS %d %d\n", num_unblanked_part, 2 * num_unblanked_part);
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%d %d\n", 1, i);
	}
	fprintf(fp, "\n");

	fprintf(fp, "CELL_TYPES %d\n", num_unblanked_part);
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%d\n", 1);
	}
	fprintf(fp, "\n");

	fprintf(fp, "POINT_DATA %d\n", num_unblanked_part);

	fprintf(fp, "SCALARS density float 1\n"); // Current particle density
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f\n", h_rho[i]);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS contact float 1\n"); // Current particle density
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f\n", glm::length(vec3_t(h_fc[i].x, h_fc[i].y, h_fc[i].z)) > 0. ? 1. : 0.);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS Temperature float 1\n"); // Current particle temperature
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f\n", h_T[i]);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS Fixed float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f\n", h_fixed[i]);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS Tool float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f\n", h_tool_p[i]);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS extruded float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f\n", h_vel_bc[i].z);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS radius float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		float_x r = sqrt(h_pos[i].x * h_pos[i].x + h_pos[i].y * h_pos[i].y);
		fprintf(fp, "%f\n", r);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS depth float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		float_x z = 50-h_pos[i].z;
		fprintf(fp, "%f\n", z);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS idx float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f\n", h_pos[i].w);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS EquivAccumPlasticStrain float 1\n"); // equivalent accumulated plastic strain
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f\n", h_eps[i]);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS eps_pl_dot float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f\n", h_eps_dot[i]);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS log(Z) float 1\n"); // zener hollomon
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;

		float_x Z = (h_eps_dot[i] > 0) ? (h_eps_dot[i] * exp(ACTIVATION_ENERGY_J_PER_MOL / (GAS_CONSTANT_J_PER_MOL_K * (h_T[i] + 273.15)))) : 0.;
		float_x logZ = (Z > 0) ? log(Z) : 0.;
		fprintf(fp, "%f\n", logZ);
	}
	fprintf(fp, "\n");

	fprintf(fp, "VECTORS velocity float \n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		fprintf(fp, "%f %f %f\n", h_vel[i].x / global_Vsf, h_vel[i].y / global_Vsf, h_vel[i].z / global_Vsf);
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS Svm float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (unsigned int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		double sxx = h_S[i][0][0] - h_p[i];
		double sxy = h_S[i][0][1];
		double sxz = h_S[i][0][2];
		double syy = h_S[i][1][1] - h_p[i];
		double syz = h_S[i][1][2];
		double szz = h_S[i][2][2] - h_p[i];

		double svm2 = (sxx * sxx + syy * syy + szz * szz) - sxx * syy - sxx * szz - syy * szz + 3.0 * (sxy * sxy + syz * syz + sxz * sxz);
		double svm = (svm2 > 0) ? sqrt(svm2) : 0.;
		fprintf(fp, "%f\n", svm);
	}
	fprintf(fp, "\n");

	fclose(fp);

	// Compute reaction force: sum of z-components of contact and tangential forces in contact with the die
	double reaction_force = 0.0;
	for (int i = 0; i < n; i++)
	{
		if (h_blanked[i] == 1.)
			continue;
		if (h_vel[i].w == 1) // only consider particles that had contact with the die
			reaction_force += (double)h_fc[i].z + (double)h_ft[i].z;
	}

	// Save reaction force to CSV
	FILE *m_reaction = fopen("Results_summary/reaction_force.csv", "a+");
	double ct_react = global_time_current * global_Vsf;
	fprintf(m_reaction, "%.2f, %.6f\n", ct_react, reaction_force * -1e-9); // Convert g mm to kN
	fflush(m_reaction);
	fclose(m_reaction);

	// Generate plot for reaction force
	generate_gnuplot_script_with_ylabel("Results_summary/plot_reaction_force.gp", "Results_summary/ct_vs_reaction_force.png", "Time vs Reaction Force", "Results_summary/reaction_force.csv", "Reaction Force [KN]");

	report_die_displacement();
	report_temp(h_T, h_pos, h_blanked, h_fixed, n, h_vel_bc);
}

void vtk_writer_write(tool_3d_gpu *tool, char filename[256])
{ // write tool, based on iwf_mfree version, hand in filename
	auto tris = tool->get_cpu_tris();
	auto positions = tool->get_cpu_pos();

	unsigned int ntri = tris.size();	  // numtool_3d_gpu *toolber of triangles
	unsigned int npos = positions.size(); // number of positions

	char buf[256];
	sprintf(buf, "%s_%09d.vtk", filename, global_time_step);
	FILE *fp = fopen(buf, "w+");

	fprintf(fp, "# vtk DataFile Version 2.0\n");
	fprintf(fp, "mfree iwf\n");
	fprintf(fp, "ASCII\n");
	fprintf(fp, "\n");

	fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
	fprintf(fp, "POINTS %d float\n", npos);

	for (auto it = positions.begin(); it != positions.end(); ++it)
	{
		glm::dvec3 pos(it->x, it->y, it->z);
		fprintf(fp, "%f %f %f\n", pos.x, pos.y, pos.z);
	}
	fprintf(fp, "\n");

	fprintf(fp, "CELLS %d %d\n", ntri, 3 * ntri + ntri);

	for (auto it = tris.begin(); it != tris.end(); ++it)
	{
		fprintf(fp, "%d %d %d %d\n", 3, it->i1, it->i2, it->i3);
	}
	fprintf(fp, "\n");

	fprintf(fp, "CELL_TYPES %d\n", ntri);
	for (auto it = tris.begin(); it != tris.end(); ++it)
	{
		fprintf(fp, "%d\n", 5);
	}

	fclose(fp);
}

void vtk_writer_write_unified(std::vector<tool_3d_gpu *> tools, char filename[256])
{ // write tool, based on iwf_mfree version, hand in filename

	unsigned int ntri = 0;
	unsigned int npos = 0;
	for (auto &tool : tools)
	{
		auto tris = tool->get_cpu_tris();
		auto positions = tool->get_cpu_pos();

		ntri += tris.size();	  // numtool_3d_gpu *toolber of triangles
		npos += positions.size(); // number of positions
	}

	char buf[256];
	sprintf(buf, "%s_%09d.vtk", filename, global_time_step);
	FILE *fp = fopen(buf, "w+");

	fprintf(fp, "# vtk DataFile Version 2.0\n");
	fprintf(fp, "mfree iwf\n");
	fprintf(fp, "ASCII\n");
	fprintf(fp, "\n");

	fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
	fprintf(fp, "POINTS %d float\n", npos);

	std::vector<int> offsets;
	offsets.push_back(0);
	for (auto &tool : tools)
	{
		auto positions = tool->get_cpu_pos();
		for (auto it = positions.begin(); it != positions.end(); ++it)
		{
			glm::dvec3 pos(it->x, it->y, it->z);
			fprintf(fp, "%f %f %f\n", pos.x, pos.y, pos.z);
		}
		offsets.push_back(positions.size());
	}
	fprintf(fp, "\n");

	std::vector<int> prefix_sum(offsets.size());
	std::partial_sum(offsets.begin(), offsets.end(), prefix_sum.begin());

	fprintf(fp, "CELLS %d %d\n", ntri, 3 * ntri + ntri);
	unsigned int iter = 0;
	for (auto &tool : tools)
	{
		auto tris = tool->get_cpu_tris();
		int offset = prefix_sum[iter];
		for (auto it = tris.begin(); it != tris.end(); ++it)
		{
			fprintf(fp, "%d %d %d %d\n", 3, it->i1 + offset, it->i2 + offset, it->i3 + offset);
		}
		iter++;
	}
	fprintf(fp, "\n");

	fprintf(fp, "CELL_TYPES %d\n", ntri);
	for (auto &tool : tools)
	{
		auto tris = tool->get_cpu_tris();
		for (auto it = tris.begin(); it != tris.end(); ++it)
		{
			fprintf(fp, "%d\n", 5);
		}
	}

	fprintf(fp, "POINT_DATA %d\n", npos);

	fprintf(fp, "SCALARS id float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (int i = 0; i < tools.size(); i++)
	{
		for (auto &it : tools[i]->get_cpu_pos())
		{
			fprintf(fp, "%d\n", i);
		}
	}
	fprintf(fp, "\n");

	fprintf(fp, "SCALARS active float 1\n");
	fprintf(fp, "LOOKUP_TABLE default\n");
	for (int i = 0; i < tools.size(); i++)
	{
		for (auto &it : tools[i]->get_cpu_pos())
		{
			fprintf(fp, "%d\n", (tools[i]->is_alive()) ? 1 : 0);
		}
	}
	fprintf(fp, "\n");

	fclose(fp);
}

void vtk_writer_write(particle_gpu *particles, tool_3d_gpu *tool)
{
	char buf[256] = "results/vtk_tool_";

	vtk_writer_write(particles);
	vtk_writer_write(tool, buf);
}

void vtk_writer_write(tool_3d_gpu *tool, particle_gpu *particles)
{
	char buf[256] = "results/vtk_tool_";

	vtk_writer_write(particles);
	vtk_writer_write(tool, buf);
}

void vtk_writer_write(std::vector<tool_3d_gpu *> tool, particle_gpu *particles)
{

	vtk_writer_write(particles);

	unsigned int number_of_tool = 0;
	char filename[256] = "results/vtk_tool";

	if (!m_individual_tool_files)
	{
		vtk_writer_write_unified(tool, filename);
	}
	else
	{
		for (auto current_tool : tool)
		{
			sprintf(filename, "results/vtk_tool_%01d", number_of_tool);
			vtk_writer_write(current_tool, filename);
			number_of_tool++;
		}
	}

	if (global_blanking)
	{
		vtk_writer_write_blanking();
	}
}

void vtk_writer_write(particle_gpu *particles, std::vector<tool_3d_gpu *> tool)
{ // write multiple tools  & particles, based on iwf_mfree version; HK, Mo, 25.06.2018
	vtk_writer_write(tool, particles);
}
