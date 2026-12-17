
#include "predictor.h"
#include <torch/torch.h>
#include <torch/script.h>

using namespace NIBR;

template <typename T>
void NIBR::predict_missing_latents(
    std::string& predictor_model,
    std::vector<std::vector<T>>& data,
    int size_to_predict)
{
    if (data.empty())
        return;

    int latent_dims = data[0].size();
    

    torch::jit::script::Module model;

    try
    {
        model = torch::jit::load(predictor_model);
    }
    catch (const c10::Error& e)
    {
        throw std::runtime_error(
            std::string("Failed to load predictor model: ")
            + e.what()
        );
    }

    model.eval();

    const int64_t batch_size =
        static_cast<int64_t>(data.size());

    std::vector<T> input_data;
    input_data.reserve(
        static_cast<size_t>(batch_size) * latent_dims
    );

    for (const auto& row : data)
    {
        input_data.insert(
            input_data.end(),
            row.begin(),
            row.end()
        );
    }

    torch::Tensor input =
        torch::from_blob(
            input_data.data(),
            {batch_size, latent_dims},
            torch::TensorOptions()
                .dtype(torch::kFloat32)
                .device(torch::kCPU)
        ).clone();


    torch::NoGradGuard no_grad;

    std::vector<torch::jit::IValue> inputs;
    inputs.push_back(input);

    torch::Tensor output =
        model.forward(inputs).toTensor();

    // Expected shape: [batch_size, size_to_predict]
    output = output.to(torch::kCPU).contiguous();

    if (output.dim() != size_to_predict ||
        output.size(0) != batch_size ||
        output.size(1) != size_to_predict)
    {
        throw std::runtime_error(
            "Predictor returned unexpected tensor shape."
        );
    }



    auto output_accessor =
        output.accessor<T, 2>();

    for (int i = 0; i < batch_size; ++i)
    {

        T sum = output_accessor[i][0];
        T product = output_accessor[i][1];

        T discriminant = sum * sum - 4.0f * product;

        // Protect against tiny negative values from floating-point error.
        discriminant = std::max(static_cast<float>(discriminant), 0.0f);

        T root = std::sqrt(discriminant);

        T a = (sum + root) * 0.5f;
        T b = (sum - root) * 0.5f;
        data[i].push_back(a);

        data[i].push_back(b);
    }
}

template void NIBR::predict_missing_latents<float>(
    std::string&,
    std::vector<std::vector<float>>&,
    int);

template void NIBR::predict_missing_latents<double>(
    std::string&,
    std::vector<std::vector<double>>&,
    int);

template void NIBR::predict_missing_latents<at::Half>(
    std::string&,
    std::vector<std::vector<at::Half>>&,
    int);

std::vector<std::vector<float>> NIBR::predict_sum_and_product(
    std::string& predictor_model,
    std::vector<std::vector<float>>& data,
    int size_to_predict)
{
    if (data.empty())
        return std::vector<std::vector<float>>();

    int latent_dims = data[0].size();
    

    torch::jit::script::Module model;

    try
    {
        model = torch::jit::load(predictor_model);
    }
    catch (const c10::Error& e)
    {
        throw std::runtime_error(
            std::string("Failed to load predictor model: ")
            + e.what()
        );
    }

    model.eval();

    const int64_t batch_size =
        static_cast<int64_t>(data.size());

    std::vector<float> input_data;
    input_data.reserve(
        static_cast<size_t>(batch_size) * latent_dims
    );

    for (const auto& row : data)
    {
        input_data.insert(
            input_data.end(),
            row.begin(),
            row.end()
        );
    }

    std::cout << "input data size: " << input_data.size() << std::endl;

    torch::Tensor input =
        torch::from_blob(
            input_data.data(),
            {batch_size, latent_dims},
            torch::TensorOptions()
                .dtype(torch::kFloat32)
                .device(torch::kCPU)
        ).clone();


    torch::NoGradGuard no_grad;

    std::vector<torch::jit::IValue> inputs;
    inputs.push_back(input);

    torch::Tensor output =
        model.forward(inputs).toTensor();

    // Expected shape: [batch_size, size_to_predict]
    output = output.to(torch::kCPU).contiguous();

    if (output.dim() != size_to_predict ||
        output.size(0) != batch_size ||
        output.size(1) != size_to_predict)
    {
        throw std::runtime_error(
            "Predictor returned unexpected tensor shape."
        );
    }



    auto output_accessor =
        output.accessor<float, 2>();

    std::vector<std::vector<float>> outputVec(data.size());

    for (int i = 0; i < batch_size; ++i)
    {

        float sum = output_accessor[i][0];
        float product = output_accessor[i][1];

        outputVec[i].push_back(sum);
        outputVec[i].push_back(product);
    }

    return outputVec;
}

