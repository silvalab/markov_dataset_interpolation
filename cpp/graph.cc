#include "graph.hpp"
#include <algorithm>
#include <stdlib.h>  
#include <time.h>
#include "helper.hpp"	
void Graph::big_model(){
	
	std::vector<int> vect{0,1,1,2,2,3,3,4,2,5,4,5,4,9,5,8,8,9,4,10,5,6,6,10,6,7,7,11,9,11,10,11,8,7}; 
	this->N = 12;
	this->root = 4;
	roots.push_back(4);
	roots.push_back(5);
	roots.push_back(6);
	roots.push_back(10);
	this->make_pair(vect);
	
	for (int i = 0; i < edge_pairs.size(); i++) {
		//std::cout << edge_pairs[i].first << "\t" << edge_pairs[i].second << std::endl;
		edges.push_back(Edge(edge_pairs[i].first,edge_pairs[i].second));
		E++;  

	}
	
	
}

void Graph::set_topology_simple(int N, int root,std::vector<int> edgesinputvector){
	this->N = N;
	this->root = root;
	roots.push_back(root);
	this->make_pair(edgesinputvector);
	//roots.push_back(N);
	for (int i = 0; i < edge_pairs.size(); i++) {
		//std::cout << edge_pairs[i].first << "\t" << edge_pairs[i].second << std::endl;
		edges.push_back(Edge(edge_pairs[i].first,edge_pairs[i].second));
		E++;  

	}
	
}

void Graph::set_topology_hERG_add(int N, int root,std::vector<int> edgesinputvector){
	this->N = N+2;
	this->root = root;
	roots.push_back(root);
	roots.push_back(6);
	edgesinputvector.push_back(2);
	edgesinputvector.push_back(5);
	edgesinputvector.push_back(0);
	edgesinputvector.push_back(6);
	edgesinputvector.push_back(5);
	edgesinputvector.push_back(6);
/* 	edgesinputvector.push_back(0);
	edgesinputvector.push_back(5);
	edgesinputvector.push_back(2);
	edgesinputvector.push_back(6); */
	/* edgesinputvector.push_back(0);
	edgesinputvector.push_back(5);
	edgesinputvector.push_back(4);
	edgesinputvector.push_back(5); */
	this->make_pair(edgesinputvector);
	//roots.push_back(N);
	for (int i = 0; i < edge_pairs.size(); i++) {
		//std::cout << edge_pairs[i].first << "\t" << edge_pairs[i].second << std::endl;
		edges.push_back(Edge(edge_pairs[i].first,edge_pairs[i].second));
		E++;  

	}
	
}

int is_connected(std::vector<std::pair<int,int>> edge_pairs, int x, int y){
	for (int i = 0; i < edge_pairs.size(); i++) {
		if(x == edge_pairs[i].first || y == edge_pairs[i].first){
			if(x == edge_pairs[i].second || y == edge_pairs[i].second){
				return 1;
			}
		}
	}
	
	return 0;
}


void Graph::set_topology(int N, int root,std::vector<int> edgesinputvector){
	this->N = N; //this is the big model...need to get at R5A subset
	this->root = root;
	roots.push_back(root);
	this->make_pair(edgesinputvector);
	//roots.push_back(N);
	for (int i = 0; i < edge_pairs.size(); i++) {
	//	std::cout << edge_pairs[i].first << "\t" << edge_pairs[i].second << std::endl;
		edges.push_back(Edge(edge_pairs[i].first,edge_pairs[i].second));
		E++;  

	}
	/* srand (time(NULL));
	std::vector<int> random_walk_R5A;
	std::cout << "R5A generation" << std::endl;
	random_walk_R5A.push_back(root);
	int prev_candidate = root;
	for (int i = 0; i < 4; i++){
		
		int state_candidate = rand() % N;
		if(!contains(random_walk_R5A,state_candidate) && is_connected(edge_pairs,state_candidate,prev_candidate)){
			random_walk_R5A.push_back(state_candidate);
			prev_candidate = state_candidate;
		}
	}
	
	disp(random_walk_R5A); */
	
	/* srand (time(NULL));
	for (int i = 0; i < 2; i++){
		int root_candidate = rand() % N;
		if(!contains(roots,root_candidate))
			roots.push_back(root_candidate);
		else {
			
			while(contains(roots,root_candidate)){
				root_candidate = rand() % N;
			}
			roots.push_back(root_candidate);	
		}
	} */
	/*  for(int i = 0; i <edge_pairs.size(); i++){
		if(edge_pairs[i].first == root){
			roots.push_back(edge_pairs[i].second);
			break;
		}
		else if(edge_pairs[i].second == root){
			roots.push_back(edge_pairs[i].first);
			break;
		}
		
	} */
	
	// std::vector<int>::iterator it;
	/* for(int i = 0; i <edge_pairs.size(); i++){
		if(edge_pairs[i].first == roots[0]){
			if(edge_pairs[i].second != roots[1]){
				roots.push_back(edge_pairs[i].second);
				break;
			}
		}
		else if(edge_pairs[i].second == roots[0]){
			if(edge_pairs[i].first != roots[1]){
				roots.push_back(edge_pairs[i].first);
				break;
			}
		}
		else if(edge_pairs[i].first == roots[1]){
			if(edge_pairs[i].second != roots[0]){
				roots.push_back(edge_pairs[i].second);
				break;
			}
		}
		else if(edge_pairs[i].second == roots[1]){
			if(edge_pairs[i].first != roots[0]){
				roots.push_back(edge_pairs[i].first);
				break;
			}
		}
		
	} */
	
 	 /* for(int i = 0; i <edge_pairs.size(); i++){
		if(edge_pairs[i].first == roots[0]){
			if(edge_pairs[i].second != roots[1] && edge_pairs[i].second != roots[2]){
				roots.push_back(edge_pairs[i].second);
				break;
			}
		}
		else if(edge_pairs[i].second == roots[0]){
			if(edge_pairs[i].first != roots[1] && edge_pairs[i].first != roots[2]){
				roots.push_back(edge_pairs[i].first);
				break;
			}
		}
		else if(edge_pairs[i].first == roots[1]){
			if(edge_pairs[i].second != roots[0] && edge_pairs[i].second != roots[2]){
				roots.push_back(edge_pairs[i].second);
				break;
			}
		}
		else if(edge_pairs[i].second == roots[1]){
			if(edge_pairs[i].first != roots[0] && edge_pairs[i].first != roots[2]){
				roots.push_back(edge_pairs[i].first);
				break;
			}
		}
		else if(edge_pairs[i].first == roots[2]){
			if(edge_pairs[i].second != roots[0] && edge_pairs[i].second != roots[1]){
				roots.push_back(edge_pairs[i].second);
				break;
			}
		}
		else if(edge_pairs[i].second == roots[2]){
			if(edge_pairs[i].first != roots[0] && edge_pairs[i].first != roots[1]){
				roots.push_back(edge_pairs[i].first);
				break;
			}
		}  
		
	}  */
	

	  /* for(int i = 0; i <edge_pairs.size(); i++){
		if(edge_pairs[i].first == roots[0]){
			if(edge_pairs[i].second != roots[1] && edge_pairs[i].second != roots[2] && edge_pairs[i].second != roots[3]){
				roots.push_back(edge_pairs[i].second);
				break;
			}
		}
		else if(edge_pairs[i].second == roots[0]){
			if(edge_pairs[i].first != roots[1] && edge_pairs[i].first != roots[2] && edge_pairs[i].first != roots[3]){
				roots.push_back(edge_pairs[i].first);
				break;
			}
		}
		else if(edge_pairs[i].first == roots[1]){
			if(edge_pairs[i].second != roots[0] && edge_pairs[i].second != roots[2] && edge_pairs[i].second != roots[3]){
				roots.push_back(edge_pairs[i].second);
				break;
			}
		}
		else if(edge_pairs[i].second == roots[1]){
			if(edge_pairs[i].first != roots[0] && edge_pairs[i].first != roots[2] && edge_pairs[i].first != roots[3]){
				roots.push_back(edge_pairs[i].first);
				break;
			}
		}
		else if(edge_pairs[i].first == roots[2]){
			if(edge_pairs[i].second != roots[0] && edge_pairs[i].second != roots[1]&& edge_pairs[i].second != roots[3]){
				roots.push_back(edge_pairs[i].second);
				break;
			}
		}
		else if(edge_pairs[i].second == roots[2]){
			if(edge_pairs[i].first != roots[0] && edge_pairs[i].first != roots[1] && edge_pairs[i].first != roots[3]){
				roots.push_back(edge_pairs[i].first);
				break;
			}
		}
		
		else if(edge_pairs[i].first == roots[3]){
			if(edge_pairs[i].second != roots[0] && edge_pairs[i].second != roots[1]&& edge_pairs[i].second != roots[2]){
				roots.push_back(edge_pairs[i].second);
				break;
			}
		}
		else if(edge_pairs[i].second == roots[3]){
			if(edge_pairs[i].first != roots[0] && edge_pairs[i].first != roots[1] && edge_pairs[i].first != roots[2]){
				roots.push_back(edge_pairs[i].first);
				break;
			}
		}
		
	} */  

 }
 
 /* void Graph::set_topology(int N, int root,std::vector<int> edgesinputvector){
	//std::cout << "root" << root << std::endl;
	//std::cout << "edgesinputvector" << std::endl;
	//disp(edgesinputvector);	
	edgesinputvector.push_back(N);
	edgesinputvector.push_back(root);
	//disp(edgesinputvector);	
	this->N = N+1;
	this->root = root;
	roots.push_back(root);
	roots.push_back(N);
	this->make_pair(edgesinputvector); //populate edge_pairs vector
	for (int i = 0; i < edge_pairs.size(); i++) {
		//std::cout << edge_pairs[i].first << "\t" << edge_pairs[i].second << std::endl;
		edges.push_back(Edge(edge_pairs[i].first,edge_pairs[i].second));
		E++;  

	}
	
	for(int i = 0; i <edge_pairs.size(); i++){
		if(edge_pairs[i].first == root){
			if (edge_pairs[i].second != N){
				edges.push_back(Edge(edge_pairs[i].second,N));
				E++; 
			}
		}
		else if (edge_pairs[i].second == root){
			if(edge_pairs[i].first != N){
				edges.push_back(Edge(edge_pairs[i].first,N));
				E++;
			}
			
		}
		
	}

 } */



void Graph::make_pair(std::vector<int> edgesinputvector){

	if (edgesinputvector.size() % 2 != 0) {
		std::cout << "error: missing edge" << std::endl;
	}

	int twins = edgesinputvector.size()/2;
	for (int i = 1; i <= twins; i++){
		edge_pairs.push_back(std::make_pair(edgesinputvector[(2*i)-2],edgesinputvector[(2*i)-1]));

	}
}



 std::ostream& operator<< (std::ostream& os, const Graph& G) {
    os << "G.root" << "\t" << G.root << std::endl;
	for (int i=0; i<G.E; i++) {
      Edge e = G.edges[i];
      os << e.V1 << "\t" << e.V2 << std::endl;
    }
	
    return os;
  }

