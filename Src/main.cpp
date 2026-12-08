/*
Copyright (c) 2022, Fei Hou and Chiyu Wang, Institute of Software, Chinese Academy of Sciences.
All rights reserved.

The code can only be used for academic purpose, and cannot be used for commercial
purpose without written permission.

Redistribution and use in source for academic purpose, with or without modification,
are permitted provided that the following conditions are met:

Redistributions of source code must retain the above copyright notice, this list of
conditions and the following disclaimer.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO THE IMPLIED WARRANTIES
OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT
SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
TO, PROCUREMENT OF SUBSTITUTE  GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR
BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
DAMAGE.
*/

#include <vector>
#include <string>
#include <queue>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <cstdarg>
#include <omp.h>
#include <iostream>
#include <IPSR.h>
//#include <bitree_ipsr.h>
#include <graph_ipsr.h>
#include <ipsr_controller.h>
#include <o3d_api.h>
//#include <mincut_api.h>
#include <nlohmann/json.hpp>
//#include <bgl_api.h>
//#include <ipsr_estimator.h>
#include <configuration.h>
#include <graph_arg.h>
//#include <GLFW/glfw3.h>



using namespace std;

unsigned int seed = 0;

double RESET_TRESHOLD = 0.1;
int POINT_RESET_ITER = 500;
int FACE_RESET_ITER = 500;

string input_data_root = "D:/WorkData/ipsr_explore/input/";
//string input_data_root = "D:/PortableData/ZHITAI/backup/WorkData/ipsr_explore/input/";
//string out_data_root = "D:/PortableData/ZHITAI/backup/WorkData/ipsr_explore/out/";
string out_data_root = "D:/WorkData/ipsr_explore/out/";
typedef double REAL;
const unsigned int DIM = 3U;

// Set in main: the invoking command line, and where the per-patch score table is saved.
std::string command_line;
std::string patch_scores_path;

static void appendf(std::string& s, const char* fmt, ...) {
	char buf[512];
	va_list args;
	va_start(args, fmt);
	vsnprintf(buf, sizeof(buf), fmt, args);
	va_end(args);
	s += buf;
}


void classic_ipsr(const std::string& input_name, const std::string& output_path, int iters, double pointweight, int depth, int k_neighbors);
void graph_ipsr(const std::string& input_name, const std::string& output_path, int iters, double pointweight, int depth, int k_neighbors);
void bitree_ipsr(const std::string& input_name, const std::string& output_path, int iters, double pointweight, int depth, int k_neighbors);
void test_graph(const std::string& input_name, const std::string& output_path, int iters, double pointweight, int depth, int k_neighbors);

std::map <IPSR_TYPE, IPSR_ENTRANCE> IPSR_ENTRANCE_MAP = {
	{IPSR_TYPE::CLASSIC_IPSR, classic_ipsr},
	{IPSR_TYPE::BITREE_IPSR, bitree_ipsr},
	{IPSR_TYPE::GRAPH_IPSR, graph_ipsr},
	{IPSR_TYPE::TEST_GRAPH, test_graph}
};

// 计时
nlohmann::json time_cost;
lzd_tools::Timer timer(time_cost, "main");

//std::map<NodeFilter<REAL, DIM>, std::string> nodeFilterNamelist{
//    {init_enough_to_spilte,"init_enough_to_spilte"},
//    {bad_init,"bad_init"},
//    {sufficient_epoch,"sufficient_epoch"},
//    {shockingspilte,"shockingspilte"},
//    {modspilte,"modspilte"},
//    {basicspilte,"basicspilte"},
//    {forbid_filter,"forbid_filter"}
//};

static void output_logj(std::string path) {
	std::ofstream out(path);
	if (!out.is_open()) {
		std::cout << "ERROR: save log failed" << std::endl;
		return;
	}
	timer.Done();
	global_var::metric_j["time_cost"] = time_cost;
	global_var::metric_j["accumulat time cost"] = lzd_tools::AcumutableTimer::get_time_map();
	nlohmann::json log_j;
	log_j["config"] = global_var::config_j;
	log_j["metric"] = global_var::metric_j;
	//log_j["log"] = global_var::res_log_j;
	out << log_j.dump(4);
	out.close();
	
	//log文件放在log文件夹下
	std::string floder = path.substr(0, path.find_last_of("/"));
	std::string name = path.substr(path.find_last_of("/") + 1);
	std::string log_path = floder + "/log/" + name;
	rmkdir(floder + "/log/");
	std::ofstream out_log(log_path);
	if (!out_log.is_open()) {
		std::cout << "ERROR: save log failed" << std::endl;
		return;
	}
	nlohmann::json log_j2;
	log_j2["config"] = global_var::config_j;
	log_j2["log"] = global_var::res_log_j;
	out_log << log_j2.dump(4);
	out_log.close();
}

// 保存配置文件(例如common.json)
static void save_config(std::string config_name){
	nlohmann::json config_j = ConfigManager::get_config_in_config_floder(config_name);
	rmkdir(global_var::data_output_base + "/config/");
	std::string path = global_var::data_output_base + "/config/" + config_name;
	std::ofstream out(path);
	if (!out.is_open()) {
		std::cout << "ERROR: save config failed" << std::endl;
		return;
	}
	out << config_j.dump(4);
}

// 单个进行的ipsr 但使用ipsr_handle来管理
void classic_ipsr(const string& input_name, const string& output_path, int iters, double pointweight, int depth, int k_neighbors) {
	global_var::config_j["mode"] = "classic_ipsr";
	nlohmann::json classic_ipsr_confg = ConfigManager::get_config_in_config_floder("classic_ipsr.json");
	save_config("classic_ipsr.json");
	classic_ipsr_confg["RandomInitConf"]["seed"] = seed; //TODO 历史遗留问题
	IPSR_Factory<REAL,DIM> ipsr_factory(input_name, output_path, iters, pointweight, depth, k_neighbors,seed);

	NormalEstimation<REAL, DIM>* estimator = get_estimator_from_json<REAL, DIM>(classic_ipsr_confg["estimator"], output_path);
	
	//int (*_update_plan)(Period & p);
	//for (auto p : update_plane_namelist) {
	//	if(update_plane_namelist[p]==classic_ipsr)
	//}


	IPSR_HANDLE_P ipsrhp = ipsr_factory.create_single_ipsr_handle(get_update_plan_by_name(classic_ipsr_confg["update_plan"]), estimator);
		
	//std::vector<BasicIPSRFilter<REAL, DIM>*> mincutFilter, reinitFilter;
	////mincutFilter.push_back(new ModFilter<REAL, DIM>(10));
	////mincutFilter.push_back(new SufficientEpochFilter<REAL, DIM>());
	//mincutFilter.push_back(new ForbidFilter<REAL, DIM>());
	////reinitFilter.push_back(new ShockingIPSRFilter<REAL, DIM>(20));
	//reinitFilter.push_back(new ForbidFilter<REAL, DIM>());

	IpsrController<REAL, DIM>* ipsr_controller  = new SingleIpsrController<REAL,DIM>(classic_ipsr_confg["save_op"], classic_ipsr_confg["save_mesh"]);
	
	int ep = -1;
	do {
		if (ConfigManager::get_common_config()["save_grid"]) {
			ipsr_factory.save_grid(ipsrhp->_points_normals,ipsrhp->get_out_put_base("/temp/") + to_string(ep) + ".grid");
		}
		ep = ipsr_controller->iter(ipsrhp);
	} while (ep != -1);
	//fix_update(ipsrhp);
	ipsrhp->save_res();
	global_var::config_j["ipsr_controller_config"] = ipsr_controller->get_config();
	global_var::config_j["ipsr_config"] = ipsrhp->get_config();
	global_var::config_j["init_func"] = estimator->get_config();
	global_var::metric_j["res"] = ipsrhp->get_metric();
	global_var::res_log_j["ipsr_log"] = ipsrhp->get_log();
	output_logj(output_path+ipsrhp->get_resname()+"_log.json");
}

void bitree_ipsr(const string& input_name, const string& output_path, int iters, double pointweight, int depth, int k_neighbors) {
//	// the output file basename
//	string command = "PoissonRecon --in " + input_name + " --out " + output_path + "  --bType 2 --depth " + to_string(depth) + " --pointWeight " + to_string(pointweight);
//	vector<string> cmd = split(command);
//	nlohmann::json bitree_ipsr_confg = ConfigManager::get_config_in_config_floder("bitree_ipsr.json");
//	save_config("bitree_ipsr.json");
//
//	//vector<char*> argv_str(cmd.size());
//	//for (size_t i = 0; i < cmd.size(); ++i)
//	//	argv_str[i] = &cmd[i][0];
//
//	auto update_plan = get_update_plan_by_name(bitree_ipsr_confg["update_plan"]);
//	vector<pair<Point<REAL, DIM>, Normal<REAL, DIM>>> ori_points_normals;
//	ply_reader<REAL, DIM>(input_name, ori_points_normals);
//
//	// init the ipsr_handle
//	IPSR_HANDLE_P ipsrhp = new ipsr_handle<REAL, DIM>(cmd, iters, k_neighbors,update_plan,ori_points_normals,seed);
//	NormalEstimation<REAL, DIM>* estimator = get_estimator_from_json<REAL, DIM>(bitree_ipsr_confg["estimator"]);
//	ipsrhp->init(new Hoppe1994<REAL,DIM>(k_neighbors));
//
//	ipsr_bitree<REAL,DIM> bitree(ipsrhp);
//
//	REAL radius = 0.1;
//	std::vector<NodeFilter<REAL, DIM>> spiltFilter, reinitFilter;
//	std::vector<NodeOperator<REAL,DIM>> spilt_sonop;
//	//spiltFilter.push_back(shockingspilte);
//	spiltFilter.push_back(basicspilte);
//	if (bitree_ipsr_confg["if_mod_10"]) {
//		spiltFilter.push_back(modspilte);
//	}
//	////spiltFilter.push_back(init_enough_to_spilte);
//	//reinitFilter.push_back(bad_init);
//	reinitFilter.push_back(forbid_filter);// 不再重新初始化
//
//	ipsr_bitree_visitor<REAL, DIM>* merge_vistor = new ipsr_bitree_merge_visitor<REAL, DIM>(radius);
//	ipsr_bitree_visitor<REAL, DIM>* update_vistor = new ipsr_bitree_update_vistor<REAL, DIM>();
//	ipsr_bitree_visitor<REAL, DIM>* reinit_vistor = new ipsr_bitree_reinit_visitor<REAL, DIM>(new RandomInit<REAL,DIM>(seed), reinitFilter);
//	ipsr_bitree_node_bispilter<REAL, DIM>* spilter = new ipsr_bitree_node_mincut_spilter<REAL, DIM>(0.03);
//	
//	nlohmann::json spilter_conf = bitree_ipsr_confg["spilter_config"];
//	ipsr_bitree_K_spilt_visitor<REAL, DIM>* spilt_vistor = new ipsr_bitree_K_spilt_visitor<REAL, DIM>(spilter_conf["spilt_threshold"],spilter_conf["son_threshold"],spilter_conf["max_depth"], spiltFilter, spilter);
//	
//	//spilt_vistor->_son_op.push_back(random_init_op);
//
//	for (int i = 0; i < iters; i++)
//	{
//		printf("\niters %d/%d start...\n",i,iters);
//		int op_count = bitree.parallel_visit_leaves(update_vistor);
////		if (op_count <= 0) {
//	//		printf("no node updated,early stop\n");
//			//break;
//		//}
//		printf("\n%d node updateed\n", op_count);
//		printf("\nnode reinit...\n");	
//		op_count = bitree.traverse(reinit_vistor);
//		printf("\n%d node reinit\n", op_count);
//		if (op_count > 0) {
//			iters += bitree_ipsr_confg["num_init_iter_after_reinit"];
//		}
//
//		op_count = bitree.traverse(spilt_vistor);
//		printf("\n%d node spilted\n", op_count);
//		if (op_count > 0) {
//			bitree.print_tree();
//		}
//	}
//	POINTS_NORMALS op;
//	std::vector<int> belonging;
//	bitree.get_all_op(op, belonging);
//	lzd_tools::InFiniteMap<int>* color_map = new lzd_tools::RandomColorMapper<int>(belonging);
//	lzd_tools::op2ply(op, output_path + "leaves.ply", XForm<REAL, DIM + 1>().Identity(), color_map);
//
//	printf("\nstart comb tree...\n");
//	bitree.traverse(merge_vistor);
//	printf("comb finished\n");
//
//	//fix_update(ipsrhp,diri_dir_ipsr,5);
//	ipsrhp->save_res();
}

void graph_ipsr(const string& input_name, const string& output_path, int iters, double pointweight, int depth, int k_neighbors) {
	GRAPH_IPSR::assign_static_conf();
	global_var::config_j["mode"] = "graph_ipsr";
	nlohmann::json sp_config;
	nlohmann::json com_conf = ConfigManager::get_common_config();
	nlohmann::json graph_ipsr_conf = ConfigManager::get_config_in_config_floder("graph_ipsr.json");
	save_config("graph_ipsr.json");
	graph_ipsr_conf["estimator"]["RandomInitConf"]["seed"] = seed; // TODO 历史遗留问题

	int seg_depth = graph_ipsr_conf["seg_sample_depth"];
	IPSR_Factory<REAL, DIM> seg_ipsr_factory(input_name, output_path, iters, pointweight, seg_depth, k_neighbors, seed);
	IPSR_Factory<REAL, DIM> global_ipsr_factory(input_name, output_path, iters, pointweight, depth, k_neighbors, seed);
	
	NormalEstimation<REAL, DIM>* estimator = get_estimator_from_json<REAL, DIM>(graph_ipsr_conf["estimator"], output_path);
	
	// auto update_plan = comb_update7;
	auto update_plan = get_update_plan_by_name(graph_ipsr_conf["update_plan"]);
	
	vector<pair<Point<REAL, DIM>, Normal<REAL, DIM>>> raw_points_normals;
	string input_name_base = input_name.substr(0, input_name.find_last_of('.'));
	ply_reader<REAL, DIM>(input_name, raw_points_normals);

	// 读取labels
	//std::vector<int> label = lzd_tools::read_array(input_name_base + "_labels.txt");
	//aux_arg::LabelGetter<REAL, DIM> lb(ori_points_normals, label);
	
	POINTS_NORMALS unique_ori_op;
	int dpn = lzd_tools::duplicate_filter(raw_points_normals,unique_ori_op);
	printf("delect %d duplicate points\n", dpn);
	vector<pair<Point<REAL, DIM>, Normal<REAL, DIM>>> ori_points_normals = unique_ori_op;
	
	
	if (depth > 0) {
		printf("global downsampling...\n");
		ori_points_normals = global_ipsr_factory.down_sample_points(unique_ori_op, depth);
	}
	else {
		printf("skip global downsampling\n");
	}

	lzd_tools::Timer allocate_node(time_cost, "allocate_node");
	GRAPH_IPSR::NodeAllocator<REAL, DIM>* al = GRAPH_IPSR::createAllocatorByJson(graph_ipsr_conf["NodeAllocator"], ori_points_normals);
	allocate_node.Done();

	// 编排簇
	lzd_tools::Timer orchectration(time_cost, "orchectration and ipsr initialization");
	GRAPH_IPSR::linked_graph<REAL, DIM> ipsr_graph = al->op_orchestration(seg_ipsr_factory, update_plan, estimator); // 将estimate放到controller中进行
	
	sp_config["ipsr_spilter"] = al->get_config();
	ipsr_graph.update_all_op();
	for (int n = 0; n < (int)ipsr_graph._nodes.size(); n++) {
		auto& handle = ipsr_graph._nodes[n]->_handle;
		auto& op_idx = ipsr_graph._nodes[n]->_op_idx;
		auto& op_type = ipsr_graph._nodes[n]->_op_type;
		std::vector<int> norm_type(handle->_points_normals.size(), 0);
		for (int j = 0; j < (int)op_idx.size(); j++)
			norm_type[op_idx[j]] = op_type[j];
		lzd_tools::op2ply(handle->_gt_points_normals,
			handle->get_out_put_base("/debug/") + "sampled_patch_" + std::to_string(n) + ".ply",
			XForm<REAL, DIM + 1>().Identity(),
			std::make_pair(norm_type, lzd_tools::get_regular_colormap(0, 1)));
	}
	if (!ConfigManager::get_common_config()["no_save"]) {
		ipsr_graph.save_seg("/graph_ipsr/lg_seg/", "init");
		ipsr_graph.save_gt("/graph_ipsr/lg_seg/");
	}
	
	//std::vector<BasicIPSRFilter<REAL, DIM>*> mincutFilter, reinitFilter;
	//reinitFilter.push_back(new ForbidFilter<REAL, DIM>());
	//mincutFilter.push_back(new ForbidFilter<REAL, DIM>());
	IpsrController<REAL, DIM>* ipsr_controller = new SingleIpsrController<REAL,DIM>(-1,-1);
	
	
	if (com_conf["save_option"]["init_normal"] == true){
		// TODO 稍微有些麻烦,需要得到label
		POINTS_NORMALS init_op;
		ipsr_graph.get_all_op(init_op);
		assert(init_op.size() == ori_points_normals.size());
		std::string init_op_path = global_ipsr_factory.get_out_put_base() + global_ipsr_factory.get_resname() + "_init_op.ply";
		lzd_tools::op2ply(init_op, init_op_path, XForm<REAL, DIM + 1>().Identity());		
	}
	orchectration.Done();

	
	lzd_tools::Timer graph_ipsr(time_cost, "graph ipsr ");
	if (iters < 0) {
		ipsr_graph.load_seg(global_ipsr_factory.get_resname(),graph_ipsr_conf["refer_arg_flag"]);
	}
	else{
		for (int i = 0; i < iters; i++) {
			ipsr_graph.update(ipsr_controller);
			printf("\r graph iters %d/%d\n", i+1, iters);
		}
		ipsr_graph.update_all_op();

		std::string report;
		appendf(report, "\n=== Per-patch GT alignment (own points, best whole-patch flip) ===\n");
		appendf(report, "  %-8s  %-8s  %-10s  %-10s\n", "patch", "n_own", "mean_dot", "std_dot");
		// Overall row weights each patch by its own-point count, so small patches don't
		// count as much as large ones.
		double sum_mean = 0, sum_std = 0;
		size_t total_pts = 0;
		for (int n = 0; n < (int)ipsr_graph._nodes.size(); n++) {
			auto est = ipsr_graph._nodes[n]->get_self_op();
			auto gt  = ipsr_graph._nodes[n]->get_self_gt();
			double signed_sum = 0;
			for (int j = 0; j < (int)est.size(); j++)
				signed_sum += dot<REAL,DIM>(est[j].second, gt[j].second);
			double sign = signed_sum >= 0 ? 1.0 : -1.0;
			double s = 0, s2 = 0;
			for (int j = 0; j < (int)est.size(); j++) {
				double d = sign * dot<REAL,DIM>(est[j].second, gt[j].second);
				s += d;
				s2 += d * d;
			}
			double mean = est.size() > 0 ? s / est.size() : 0;
			double var  = est.size() > 1 ? s2 / est.size() - mean * mean : 0;
			double sd   = var > 0 ? sqrt(var) : 0;
			appendf(report, "  %-8d  %-8zu  %-10.4f  %-10.4f\n", n, est.size(), mean, sd);
			sum_mean += mean * est.size();
			sum_std  += sd * est.size();
			total_pts += est.size();
		}
		if (total_pts > 0)
			appendf(report, "  %-8s  %-8zu  %-10.4f  %-10.4f\n", "avg", total_pts, sum_mean / total_pts, sum_std / total_pts);
		else
			appendf(report, "  %-8s  %-8zu  (no own points in any patch)\n", "avg", total_pts);
		appendf(report, "  (avg weighted by n_own; its n_own is the total)\n");
		appendf(report, "================================================================\n");
		printf("%s", report.c_str());

		std::ofstream scores_out(patch_scores_path);
		if (scores_out.is_open()) {
			// The estimator as actually constructed, not as requested: an unknown name in
			// graph_ipsr.json silently falls back to RandomInit, and this records that.
			scores_out << "command: " << command_line << "\n"
			           << "estimator: " << estimator->get_config().dump() << "\n"
			           << report;
			printf("Wrote per-patch scores to %s\n", patch_scores_path.c_str());
		} else {
			printf("ERROR: could not write per-patch scores to %s\n", patch_scores_path.c_str());
		}
	}

	if (!ConfigManager::get_common_config()["no_save"]) {
		ipsr_graph.save_seg("/graph_ipsr/lg_seg/", "res");
	}
	graph_ipsr.Done();


	lzd_tools::Timer cal_edge(time_cost, "cal edge");
	GRAPH_IPSR::edge_weight_calculator<REAL, DIM>* consist_calculator = GRAPH_IPSR::get_edge_caculator_from_json<REAL, DIM>(graph_ipsr_conf["edge_weight_calculator"], &seg_ipsr_factory,&ipsr_graph);
	ipsr_graph.set_edge_weight_calculator(consist_calculator);
	ipsr_graph.cal_edges_weight();
	if(graph_ipsr_conf["save_wrong_edge"] == true)
	{
		ipsr_graph.save_wrong_edge();
	}
	if (graph_ipsr_conf["save_all_edge"] == true)ipsr_graph.save_all_edge();
	cal_edge.Done();


	lzd_tools::Timer flip_nodes(time_cost, "flip nodes");
	std::string path;
	// filp and combine the segments
	// int flip_alg_opt = global_var::linked_graph_filp_alg_opt::MUTI_TREE;
	printf("start flip node...\n");
	std::string arg_name = graph_ipsr_conf["FlipArgName"];
	graph_arg::FlipGraph* flip_alg_opt = graph_arg::FlipGraph::get_flip_arg_from_json(graph_ipsr_conf["FlipArgConf"][arg_name]);
	ipsr_graph.flip_graph(flip_alg_opt);
	flip_nodes.Done();

	POINTS_NORMALS res_op(raw_points_normals.size());
	lzd_tools::Timer cal_res(time_cost, "output");

	if (!ConfigManager::get_common_config()["no_save"]) {
		ipsr_graph.save_res("", "", &global_ipsr_factory);
	}
	ipsr_graph.query_res(raw_points_normals,res_op);
	global_var::metric_j["res"] = lzd_tools::PointNormalMetric<REAL, DIM>(raw_points_normals, res_op).to_json();
	if (com_conf["save_option"]["ori_est"]) {
		lzd_tools::op2ply(res_op, global_ipsr_factory.get_out_put_base() + global_ipsr_factory.get_resname() + "_ori_est.ply");
	}
	if (!ConfigManager::get_common_config()["no_save"]) {
		ipsr_graph.save_optim();
		ipsr_graph.query_res(raw_points_normals, res_op);
		global_var::metric_j["optim_res"] = lzd_tools::PointNormalMetric<REAL, DIM>(raw_points_normals, res_op).to_json();
	}

	// save log
	path = global_ipsr_factory.get_out_put_base() + global_ipsr_factory.get_resname() + "_log.json";
	sp_config["config"] = ipsr_graph.get_config();
	sp_config["init_func"] = estimator->get_config();
	global_var::config_j["graph_ipsr_config"] = sp_config;
	global_var::config_j["ipsr_controller_config"] = ipsr_controller->get_config();
	global_var::config_j["ipsr_config"] = ipsr_graph._nodes[0]->_handle->get_config();
	global_var::res_log_j["graph_ipsr_log"] = ipsr_graph.get_log();
	output_logj(path);
}

void test_graph(const string& input_name, const string& output_path, int iters, double pointweight, int depth, int k_neighbors) {
	// using namespace graph_arg;
	// IPSR_Factory<REAL, DIM> ipsr_factory(input_name, output_path, iters, pointweight, depth, k_neighbors, seed);
	// std::string topology_path = ipsr_factory.get_out_put_base("/graph_ipsr/") + "graph_topology.json";
	// std::ifstream i(topology_path);
	// nlohmann::json j;
	// i >> j;
	// graph_arg::FlipableGraph g(j);
	// std::vector< FlipGraph*> algs = { new ForestFlip() ,new ChoseBestFlip(new ForestFlip(),30),new VoteFlip(new ForestFlip(),30),new OptimFlip()};
	// for (int i = 0; i < algs.size(); i++) {
	// 	g.reset_flip_status();
	// 	FlipGraph* flip_arg = algs[i];
	// 	printf("acc before flip = %f\n", graph_arg::cal_flip_acc(g._nodes));
	// 	cout << "use flip alg config: ";
	// 	cout << flip_arg->get_config()["name"] << endl;
	// 	auto res = flip_arg->flip(&g);
	// 	printf("acc after flip = %f\n\n", graph_arg::cal_flip_acc(g._nodes));
	// }
	// //flip_arg = new ChoseBestFlip();
	
	// POINTS_NORMALS ori_points_normals;
	// string input_name_base = input_name.substr(0, input_name.find_last_of('.'));
	// ply_reader<REAL, DIM>(input_name, ori_points_normals);

	// SpectralCluster<REAL, DIM> sc(new EuclideanMeasurer<REAL, DIM>());
	// std::vector<int> labels = sc.spectral_cluster(ori_points_normals, 2);
	// // IPSR_Factory<REAL,DIM> ipsr_factory(input_name, output_path, iters, pointweight, depth, k_neighbors);
	// lzd_tools::InFiniteMap<int>* color_map = new lzd_tools::RandomColorMapper<int>(labels);
	// lzd_tools::op2ply(ori_points_normals, output_path + "labels.ply", XForm<REAL, DIM + 1>().Identity(), color_map);

}

void betweenness(const string& input_name, const string& output_path, int iters, double pointweight, int depth, int k_neighbors) {

}

int main(int argc, char *argv[])
{
	#pragma omp parallel
	{
		#pragma omp single
		std::cout << "OpenMP: " << omp_get_num_threads() << " threads ("
		          << omp_get_max_threads() << " max)" << std::endl;
	}

	// Reconstruction runs as a subprocess; point it at the sibling binary before any
	// call site needs it, so no PATH setup is required.
	poisson_subprocess::resolve_binary(argv[0]);

	std::string input_path;
	std::string output_path;     // FILE path for the oriented point cloud
	std::string mode = "graph";  // "classic" or "graph"
	std::string config_folder;   // optional override
	int iters = 30;
	double pointweight = 10;
	int depth = 10;
	int k_neighbors = 10;

	auto print_usage = [&]() {
		printf("Usage: %s --in <path> --out <path> [options]\n", argv[0]);
		printf("  --in            input point cloud (.ply)\n");
		printf("  --out           output oriented point cloud (.ply)\n");
		printf("  --mode          classic | graph    (default: graph)\n");
		printf("  --iters         IPSR iterations    (default: 30; use 0 to skip)\n");
		printf("  --depth         octree depth       (default: 10)\n");
		printf("  --pointWeight   SPSR point weight  (default: 10.0)\n");
		printf("  --neighbors     k for kNN          (default: 10)\n");
		printf("  --seed          random seed        (default: 0)\n");
		printf("  --config_folder override config dir (auto-located by default)\n");
	};

	if (argc < 2) { print_usage(); return 0; }

	for (int i = 0; i < argc; i++) {
		std::string arg = argv[i];
		if (i > 0) command_line += " ";
		command_line += arg.find(' ') != std::string::npos ? "\"" + arg + "\"" : arg;
	}

	for (int i = 1; i < argc; i += 2) {
		if (i + 1 >= argc) { print_usage(); return 1; }
		std::string flag = argv[i];
		if      (flag == "--in")            input_path = argv[i + 1];
		else if (flag == "--out")           output_path = argv[i + 1];
		else if (flag == "--mode")          mode = argv[i + 1];
		else if (flag == "--iters")         iters = (int)strtol(argv[i + 1], nullptr, 10);
		else if (flag == "--depth")         depth = (int)strtol(argv[i + 1], nullptr, 10);
		else if (flag == "--pointWeight")   pointweight = strtod(argv[i + 1], nullptr);
		else if (flag == "--neighbors")     k_neighbors = (int)strtol(argv[i + 1], nullptr, 10);
		else if (flag == "--seed")          seed = strtol(argv[i + 1], nullptr, 10);
		else if (flag == "--config_folder") config_folder = argv[i + 1];
		else {
			printf("unknown parameter: %s\n", argv[i]);
			print_usage();
			return 1;
		}
	}

	if (input_path.empty() || output_path.empty()) {
		printf("error: --in and --out are required\n");
		print_usage();
		return 1;
	}
	if (!std::filesystem::exists(input_path)) {
		printf("error: input file does not exist: %s\n", input_path.c_str());
		return 1;
	}

	// Resolve config dir: explicit override, or auto-locate near the executable / CWD
	if (!config_folder.empty()) {
		if (ConfigManager::check_config_floder(config_folder)) {
			ConfigManager::config_floder = config_folder;
		} else {
			printf("invalid config folder: %s\n", config_folder.c_str());
			return 1;
		}
	} else {
		std::filesystem::path exe_dir = std::filesystem::path(argv[0]).parent_path();
		bool found = false;
		for (auto p : { exe_dir / "../../../conf/default",
		                exe_dir / "../../conf/default",
		                exe_dir / "conf/default",
		                std::filesystem::path("conf/default") }) {
			if (std::filesystem::exists(p / "common.json")) {
				ConfigManager::config_floder = std::filesystem::canonical(p).string() + "/";
				found = true;
				break;
			}
		}
		if (!found) {
			printf("error: could not auto-locate conf/default; pass --config_folder\n");
			return 1;
		}
	}

	IPSR_TYPE ipsr_type;
	if      (mode == "classic") ipsr_type = IPSR_TYPE::CLASSIC_IPSR;
	else if (mode == "graph")   ipsr_type = IPSR_TYPE::GRAPH_IPSR;
	else {
		printf("invalid --mode: %s (use 'classic' or 'graph')\n", mode.c_str());
		return 1;
	}

	// Intermediate dir lives next to the user's --out file
	std::filesystem::path out_file(output_path);
	std::filesystem::path intermediate_dir = out_file.parent_path() / "intermediate";
	std::filesystem::create_directories(intermediate_dir);

	// Internal pipeline treats output_path as a directory prefix; trailing slash matches
	// the existing concatenation pattern (e.g. `output_path + resname + "_ori_est.ply"`).
	std::string subroutine_output = intermediate_dir.string() + "/";

	patch_scores_path = (out_file.parent_path() / (out_file.stem().string() + "_patch_scores.txt")).string();

	// Legacy globals — kept harmless for any code paths that still reference them
	input_data_root = "";
	out_data_root = out_file.parent_path().string() + "/";

	printf("\nIterative Poisson Surface Reconstruction (iPSR)\n");
	printf("Parameters:\n");
	printf("--in          %s\n", input_path.c_str());
	printf("--out         %s\n", output_path.c_str());
	printf("intermediate  %s\n", subroutine_output.c_str());
	printf("--mode        %s\n", mode.c_str());
	printf("--iters       %d\n", iters);
	printf("--pointWeight %f\n", pointweight);
	printf("--depth       %d\n", depth);
	printf("--neighbors   %d\n\n", k_neighbors);

	global_var::config_j["iters"] = iters;
	global_var::config_j["pointweight"] = pointweight;
	global_var::config_j["depth"] = depth;
	global_var::config_j["k_neighbors"] = k_neighbors;
	global_var::config_j["seed"] = seed;
	global_var::config_j["input_path"] = input_path;
	global_var::config_j["output_path"] = subroutine_output;

	global_var::data_output_base = subroutine_output;

	timer.Start();

	save_config("common.json");
	IPSR_ENTRANCE ipsr = IPSR_ENTRANCE_MAP[ipsr_type];
	ipsr(input_path, subroutine_output, iters, pointweight, depth, k_neighbors);

	// The pipeline writes <intermediate>/<resname>_ori_est.ply when save_option.ori_est
	// is true (the default). Find it and copy to the user's --out path.
	IPSR_Factory<REAL, DIM> resname_factory(input_path, subroutine_output, iters, pointweight, depth, k_neighbors, seed);
	std::filesystem::path ori_est_path = std::filesystem::path(subroutine_output) / (resname_factory.get_resname() + "_ori_est.ply");
	if (std::filesystem::exists(ori_est_path)) {
		std::filesystem::copy_file(ori_est_path, output_path, std::filesystem::copy_options::overwrite_existing);
		printf("\nWrote oriented point cloud to %s\n", output_path.c_str());
	} else {
		printf("\nWARNING: expected oriented point cloud at %s but it was not produced\n", ori_est_path.string().c_str());
		printf("(Check that save_option.ori_est is true in common.json)\n");
	}

	printf("%s", lzd_tools::AcumutableTimer::get_time_map().dump(4).c_str());
	printf("Main finish sussfully!!!");
	return 0;
}