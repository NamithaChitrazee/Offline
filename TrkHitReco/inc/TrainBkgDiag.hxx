//Code generated automatically by TMVA for Inference of Model file [TrainBkgDiag.h5] at [Tue Dec  8 00:38:40 2026] 

#ifndef ROOT_TMVA_SOFIE_TRAINBKGDIAG
#define ROOT_TMVA_SOFIE_TRAINBKGDIAG

#include <algorithm>
#include <cmath>
#include <vector>
#include "TMVA/SOFIE_common.hxx"
#include <fstream>

namespace TMVA_SOFIE_TrainBkgDiag{
namespace BLAS{
	extern "C" void sgemv_(const char * trans, const int * m, const int * n, const float * alpha, const float * A,
	                       const int * lda, const float * X, const int * incx, const float * beta, const float * Y, const int * incy);
	extern "C" void sgemm_(const char * transa, const char * transb, const int * m, const int * n, const int * k,
	                       const float * alpha, const float * A, const int * lda, const float * B, const int * ldb,
	                       const float * beta, float * C, const int * ldc);
}//BLAS
struct Session {
std::vector<float> fTensor_dense43kernel0 = std::vector<float>(14);
float * tensor_dense43kernel0 = fTensor_dense43kernel0.data();
std::vector<float> fTensor_dense42bias0 = std::vector<float>(14);
float * tensor_dense42bias0 = fTensor_dense42bias0.data();
std::vector<float> fTensor_dense43bias0 = std::vector<float>(1);
float * tensor_dense43bias0 = fTensor_dense43bias0.data();
std::vector<float> fTensor_dense42kernel0 = std::vector<float>(196);
float * tensor_dense42kernel0 = fTensor_dense42kernel0.data();
std::vector<float> fTensor_dense40bias0 = std::vector<float>(14);
float * tensor_dense40bias0 = fTensor_dense40bias0.data();
std::vector<float> fTensor_dense41bias0 = std::vector<float>(14);
float * tensor_dense41bias0 = fTensor_dense41bias0.data();
std::vector<float> fTensor_dense41kernel0 = std::vector<float>(196);
float * tensor_dense41kernel0 = fTensor_dense41kernel0.data();
std::vector<float> fTensor_dense40kernel0 = std::vector<float>(98);
float * tensor_dense40kernel0 = fTensor_dense40kernel0.data();
std::vector<float> fTensor_dense43Sigmoid0 = std::vector<float>(1);
float * tensor_dense43Sigmoid0 = fTensor_dense43Sigmoid0.data();
std::vector<float> fTensor_dense40Dense = std::vector<float>(14);
float * tensor_dense40Dense = fTensor_dense40Dense.data();
std::vector<float> fTensor_dense41Dense = std::vector<float>(14);
float * tensor_dense41Dense = fTensor_dense41Dense.data();
std::vector<float> fTensor_dense43bias0bcast = std::vector<float>(1);
float * tensor_dense43bias0bcast = fTensor_dense43bias0bcast.data();
std::vector<float> fTensor_dense43Dense = std::vector<float>(1);
float * tensor_dense43Dense = fTensor_dense43Dense.data();
std::vector<float> fTensor_dense42Dense = std::vector<float>(14);
float * tensor_dense42Dense = fTensor_dense42Dense.data();
std::vector<float> fTensor_dense42bias0bcast = std::vector<float>(14);
float * tensor_dense42bias0bcast = fTensor_dense42bias0bcast.data();
std::vector<float> fTensor_dense42Relu0 = std::vector<float>(14);
float * tensor_dense42Relu0 = fTensor_dense42Relu0.data();
std::vector<float> fTensor_dense41Relu0 = std::vector<float>(14);
float * tensor_dense41Relu0 = fTensor_dense41Relu0.data();
std::vector<float> fTensor_dense40bias0bcast = std::vector<float>(14);
float * tensor_dense40bias0bcast = fTensor_dense40bias0bcast.data();
std::vector<float> fTensor_dense41bias0bcast = std::vector<float>(14);
float * tensor_dense41bias0bcast = fTensor_dense41bias0bcast.data();
std::vector<float> fTensor_dense40Relu0 = std::vector<float>(14);
float * tensor_dense40Relu0 = fTensor_dense40Relu0.data();


Session(std::string filename ="") {
   if (filename.empty()) filename = "TrainBkgDiag.dat";
   std::ifstream f;
   f.open(filename);
   if (!f.is_open()) {
      throw std::runtime_error("tmva-sofie failed to open file for input weights");
   }
   std::string tensor_name;
   size_t length;
   f >> tensor_name >> length;
   if (tensor_name != "tensor_dense43kernel0" ) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor name; expected name is tensor_dense43kernel0 , read " + tensor_name;
      throw std::runtime_error(err_msg);
    }
   if (length != 14) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor size; expected size is 14 , read " + std::to_string(length) ;
      throw std::runtime_error(err_msg);
    }
   for (size_t i = 0; i < length; ++i)
      f >> tensor_dense43kernel0[i];
   f >> tensor_name >> length;
   if (tensor_name != "tensor_dense42bias0" ) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor name; expected name is tensor_dense42bias0 , read " + tensor_name;
      throw std::runtime_error(err_msg);
    }
   if (length != 14) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor size; expected size is 14 , read " + std::to_string(length) ;
      throw std::runtime_error(err_msg);
    }
   for (size_t i = 0; i < length; ++i)
      f >> tensor_dense42bias0[i];
   f >> tensor_name >> length;
   if (tensor_name != "tensor_dense43bias0" ) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor name; expected name is tensor_dense43bias0 , read " + tensor_name;
      throw std::runtime_error(err_msg);
    }
   if (length != 1) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor size; expected size is 1 , read " + std::to_string(length) ;
      throw std::runtime_error(err_msg);
    }
   for (size_t i = 0; i < length; ++i)
      f >> tensor_dense43bias0[i];
   f >> tensor_name >> length;
   if (tensor_name != "tensor_dense42kernel0" ) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor name; expected name is tensor_dense42kernel0 , read " + tensor_name;
      throw std::runtime_error(err_msg);
    }
   if (length != 196) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor size; expected size is 196 , read " + std::to_string(length) ;
      throw std::runtime_error(err_msg);
    }
   for (size_t i = 0; i < length; ++i)
      f >> tensor_dense42kernel0[i];
   f >> tensor_name >> length;
   if (tensor_name != "tensor_dense40bias0" ) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor name; expected name is tensor_dense40bias0 , read " + tensor_name;
      throw std::runtime_error(err_msg);
    }
   if (length != 14) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor size; expected size is 14 , read " + std::to_string(length) ;
      throw std::runtime_error(err_msg);
    }
   for (size_t i = 0; i < length; ++i)
      f >> tensor_dense40bias0[i];
   f >> tensor_name >> length;
   if (tensor_name != "tensor_dense41bias0" ) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor name; expected name is tensor_dense41bias0 , read " + tensor_name;
      throw std::runtime_error(err_msg);
    }
   if (length != 14) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor size; expected size is 14 , read " + std::to_string(length) ;
      throw std::runtime_error(err_msg);
    }
   for (size_t i = 0; i < length; ++i)
      f >> tensor_dense41bias0[i];
   f >> tensor_name >> length;
   if (tensor_name != "tensor_dense41kernel0" ) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor name; expected name is tensor_dense41kernel0 , read " + tensor_name;
      throw std::runtime_error(err_msg);
    }
   if (length != 196) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor size; expected size is 196 , read " + std::to_string(length) ;
      throw std::runtime_error(err_msg);
    }
   for (size_t i = 0; i < length; ++i)
      f >> tensor_dense41kernel0[i];
   f >> tensor_name >> length;
   if (tensor_name != "tensor_dense40kernel0" ) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor name; expected name is tensor_dense40kernel0 , read " + tensor_name;
      throw std::runtime_error(err_msg);
    }
   if (length != 98) {
      std::string err_msg = "TMVA-SOFIE failed to read the correct tensor size; expected size is 98 , read " + std::to_string(length) ;
      throw std::runtime_error(err_msg);
    }
   for (size_t i = 0; i < length; ++i)
      f >> tensor_dense40kernel0[i];
   f.close();
   {
      float * data = TMVA::Experimental::SOFIE::UTILITY::UnidirectionalBroadcast<float>(tensor_dense40bias0,{ 14 }, { 1 , 14 });
      std::copy(data, data + 14, tensor_dense40bias0bcast);
      delete [] data;
   }
   {
      float * data = TMVA::Experimental::SOFIE::UTILITY::UnidirectionalBroadcast<float>(tensor_dense41bias0,{ 14 }, { 1 , 14 });
      std::copy(data, data + 14, tensor_dense41bias0bcast);
      delete [] data;
   }
   {
      float * data = TMVA::Experimental::SOFIE::UTILITY::UnidirectionalBroadcast<float>(tensor_dense42bias0,{ 14 }, { 1 , 14 });
      std::copy(data, data + 14, tensor_dense42bias0bcast);
      delete [] data;
   }
   {
      float * data = TMVA::Experimental::SOFIE::UTILITY::UnidirectionalBroadcast<float>(tensor_dense43bias0,{ 1 }, { 1 , 1 });
      std::copy(data, data + 1, tensor_dense43bias0bcast);
      delete [] data;
   }
}

std::vector<float> infer(float* tensor_input11){

//--------- Gemm
   char op_0_transA = 'n';
   char op_0_transB = 'n';
   int op_0_m = 1;
   int op_0_n = 14;
   int op_0_k = 7;
   float op_0_alpha = 1;
   float op_0_beta = 1;
   int op_0_lda = 7;
   int op_0_ldb = 14;
   std::copy(tensor_dense40bias0bcast, tensor_dense40bias0bcast + 14, tensor_dense40Dense);
   BLAS::sgemm_(&op_0_transB, &op_0_transA, &op_0_n, &op_0_m, &op_0_k, &op_0_alpha, tensor_dense40kernel0, &op_0_ldb, tensor_input11, &op_0_lda, &op_0_beta, tensor_dense40Dense, &op_0_n);

//------ RELU
   for (int id = 0; id < 14 ; id++){
      tensor_dense40Relu0[id] = ((tensor_dense40Dense[id] > 0 )? tensor_dense40Dense[id] : 0);
   }

//--------- Gemm
   char op_2_transA = 'n';
   char op_2_transB = 'n';
   int op_2_m = 1;
   int op_2_n = 14;
   int op_2_k = 14;
   float op_2_alpha = 1;
   float op_2_beta = 1;
   int op_2_lda = 14;
   int op_2_ldb = 14;
   std::copy(tensor_dense41bias0bcast, tensor_dense41bias0bcast + 14, tensor_dense41Dense);
   BLAS::sgemm_(&op_2_transB, &op_2_transA, &op_2_n, &op_2_m, &op_2_k, &op_2_alpha, tensor_dense41kernel0, &op_2_ldb, tensor_dense40Relu0, &op_2_lda, &op_2_beta, tensor_dense41Dense, &op_2_n);

//------ RELU
   for (int id = 0; id < 14 ; id++){
      tensor_dense41Relu0[id] = ((tensor_dense41Dense[id] > 0 )? tensor_dense41Dense[id] : 0);
   }

//--------- Gemm
   char op_4_transA = 'n';
   char op_4_transB = 'n';
   int op_4_m = 1;
   int op_4_n = 14;
   int op_4_k = 14;
   float op_4_alpha = 1;
   float op_4_beta = 1;
   int op_4_lda = 14;
   int op_4_ldb = 14;
   std::copy(tensor_dense42bias0bcast, tensor_dense42bias0bcast + 14, tensor_dense42Dense);
   BLAS::sgemm_(&op_4_transB, &op_4_transA, &op_4_n, &op_4_m, &op_4_k, &op_4_alpha, tensor_dense42kernel0, &op_4_ldb, tensor_dense41Relu0, &op_4_lda, &op_4_beta, tensor_dense42Dense, &op_4_n);

//------ RELU
   for (int id = 0; id < 14 ; id++){
      tensor_dense42Relu0[id] = ((tensor_dense42Dense[id] > 0 )? tensor_dense42Dense[id] : 0);
   }

//--------- Gemm
   char op_6_transA = 'n';
   char op_6_transB = 'n';
   int op_6_m = 1;
   int op_6_n = 1;
   int op_6_k = 14;
   float op_6_alpha = 1;
   float op_6_beta = 1;
   int op_6_lda = 14;
   int op_6_ldb = 1;
   std::copy(tensor_dense43bias0bcast, tensor_dense43bias0bcast + 1, tensor_dense43Dense);
   BLAS::sgemm_(&op_6_transB, &op_6_transA, &op_6_n, &op_6_m, &op_6_k, &op_6_alpha, tensor_dense43kernel0, &op_6_ldb, tensor_dense42Relu0, &op_6_lda, &op_6_beta, tensor_dense43Dense, &op_6_n);
	for (int id = 0; id < 1 ; id++){
		tensor_dense43Sigmoid0[id] = 1 / (1 + std::exp( - tensor_dense43Dense[id]));
	}
   std::vector<float> ret (tensor_dense43Sigmoid0, tensor_dense43Sigmoid0 + 1);
   return ret;
}
};
} //TMVA_SOFIE_TrainBkgDiag

#endif  // ROOT_TMVA_SOFIE_TRAINBKGDIAG
