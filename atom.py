"""
Train a tiny PyTorch model on GPU, then extract its weights.
Goal: learn y = 2*x1 + 3*x2 + 1
"""

import torch
import torch.nn as nn

torch.manual_seed(42)
device = "cuda" if torch.cuda.is_available() else "cpu"
print(f"Using device: {device}")
if device == "cuda":
    print(f"GPU: {torch.cuda.get_device_name(0)}")
print()

# --- 1) Fake data (true rule: y = 2*x1 + 3*x2 + 1) ---
X = torch.tensor([
    [1.0, 1.0],
    [2.0, 1.0],
    [3.0, 2.0],
    [4.0, 3.0],
    [5.0, 2.0],
    [1.5, 2.5],
    [3.5, 1.5],
    [2.5, 3.0],
], device=device)
y_true = (2 * X[:, 0] + 3 * X[:, 1] + 1).unsqueeze(1)

# --- 2) Model: one linear neuron ---
model = nn.Linear(in_features=2, out_features=1).to(device)
loss_fn = nn.MSELoss()
optimizer = torch.optim.SGD(model.parameters(), lr=0.01)

print("BEFORE training")
print(f"  weights W = {model.weight.data.cpu().numpy()}")
print(f"  bias    b = {model.bias.data.cpu().numpy()}")
print()

# --- 3) Train ---
for epoch in range(1, 501):
    y_pred = model(X)
    loss = loss_fn(y_pred, y_true)

    optimizer.zero_grad()
    loss.backward()       # compute gradients
    optimizer.step()      # update weights

    if epoch % 100 == 0:
        print(f"epoch {epoch:3d}  loss={loss.item():.4f}")

# --- 4) Extract weights ---
W = model.weight.detach().cpu().numpy()
b = model.bias.detach().cpu().numpy()

print()
print("AFTER training (extracted weights)")
print(f"  weights W = {W}")
print(f"  bias    b = {b}")
print()
print("True rule was:  y = 2*x1 + 3*x2 + 1")
print(f"Learned rule:  y ≈ {W[0, 0]:.2f}*x1 + {W[0, 1]:.2f}*x2 + {b[0]:.2f}")
print()

# --- 5) Test one new example ---
new_x = torch.tensor([[4.0, 2.0]], device=device)
pred = model(new_x).item()
actual = 2 * 4.0 + 3 * 2.0 + 1
print(f"Test  x=[4, 2]  pred={pred:.2f}  actual={actual:.2f}")
print()

# --- 6) Save weights to a file ---
weights_path = "weights.pt"
torch.save({k: v.cpu() for k, v in model.state_dict().items()}, weights_path)
print(f"Saved weights to: {weights_path}")

# --- 7) Open the file and show what's inside ---
loaded = torch.load(weights_path, weights_only=True)
print()
print("INSIDE weights.pt:")
for name, tensor in loaded.items():
    print(f"  key   : {name}")
    print(f"  shape : {tuple(tensor.shape)}")
    print(f"  values: {tensor.cpu().numpy()}")
    print()
