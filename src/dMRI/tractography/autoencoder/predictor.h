#pragma once

#include <torch/torch.h>
#include <torch/script.h>

namespace NIBR 
{
    template <typename T>
    void predict_missing_latents(std::string& predictor_model, std::vector<std::vector<T>>& data, int size_to_predict);
    std::vector<std::vector<float>> predict_sum_and_product(std::string& predictor_model, std::vector<std::vector<float>>& data, int size_to_predict);
}

